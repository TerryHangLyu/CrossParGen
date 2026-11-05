from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path
from typing import Any, Callable

from . import __version__
from .audit import utc_timestamp, write_json


ENVIRONMENT_ARCHIVES = {
    "main": "crosspargen-main.tar.gz",
    "qm": "crosspargen-qm.tar.gz",
    "lammps": "crosspargen-lammps.tar.gz",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _default_sidecar_prefix(main_prefix: Path, *names: str) -> Path:
    candidates = [main_prefix.parent / name for name in names]
    return next((candidate for candidate in candidates if candidate.is_dir()), candidates[0])


def _resolve_prefixes(
    *,
    main_prefix: Path | None,
    qm_prefix: Path | None,
    lammps_prefix: Path | None,
    environment: dict[str, str] | None = None,
) -> dict[str, Path]:
    env = os.environ if environment is None else environment
    # The interpreter executing CrossParGen is authoritative. CONDA_PREFIX can be
    # stale when an absolute environment Python/console script is launched
    # from a shell that still has another Conda environment activated.
    main = Path(main_prefix or sys.prefix).expanduser().resolve()
    qm = Path(
        qm_prefix
        or env.get("CROSSPARGEN_QM_PREFIX")
        or _default_sidecar_prefix(main, "crosspargen-qm", "xpoly-qm")
    ).expanduser().resolve()
    lammps = Path(
        lammps_prefix
        or env.get("CROSSPARGEN_LAMMPS_PREFIX")
        or _default_sidecar_prefix(main, "crosspargen-lammps", "xpoly-lammps")
    ).expanduser().resolve()
    return {"main": main, "qm": qm, "lammps": lammps}


def _validate_prefixes(prefixes: dict[str, Path]) -> None:
    requirements = {
        "main": ("bin/python", "bin/gmx", "conda-meta"),
        "qm": ("bin/python", "bin/xtb", "conda-meta"),
        "lammps": ("bin/lmp", "bin/mpiexec", "conda-meta"),
    }
    failures: list[str] = []
    for key, required in requirements.items():
        prefix = prefixes[key]
        if not prefix.is_dir():
            failures.append(f"{key}: missing environment directory {prefix}")
            continue
        for relative in required:
            if not (prefix / relative).exists():
                failures.append(f"{key}: missing {prefix / relative}")
    if failures:
        raise RuntimeError("Cannot build Slurm bundle:\n" + "\n".join(failures))


def _conda_pack_executable(requested: str | None) -> str:
    if requested:
        candidate = Path(requested).expanduser()
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate.resolve())
        found = shutil.which(requested)
        if found:
            return str(Path(found).resolve())
        raise RuntimeError(f"conda-pack executable was not found: {requested}")
    found = shutil.which("conda-pack")
    if found:
        return str(Path(found).resolve())
    raise RuntimeError(
        "conda-pack is required to create a relocatable bundle. Update the "
        "CrossParGen main environment or run: conda install -n <CrossParGen-env> -c "
        "conda-forge conda-pack"
    )


def _pack_environment(executable: str, prefix: Path, destination: Path) -> None:
    completed = subprocess.run(
        [
            executable,
            "--prefix",
            str(prefix),
            "--output",
            str(destination),
            "--format",
            "tar.gz",
            "--force",
            "--ignore-editable-packages",
        ],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"conda-pack failed for {prefix} (exit {completed.returncode}):\n"
            f"{completed.stdout[-12000:]}"
        )


def _gromacs_build_metadata(executable: Path) -> dict[str, Any]:
    completed = subprocess.run(
        [str(executable), "--version"],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=30,
        check=False,
    )
    output = completed.stdout

    def value(label: str) -> str | None:
        match = re.search(rf"^{re.escape(label)}:\s*(.+)$", output, re.MULTILINE)
        return match.group(1).strip() if match else None

    cuda_flags = value("CUDA compiler flags") or ""
    cuda_targets = re.findall(
        r"--generate-code=arch=compute_\d+,code=(sm|compute)_(\d+)",
        cuda_flags,
    )
    return {
        "returncode": completed.returncode,
        "version": value("GROMACS version"),
        "simd": value("SIMD instructions"),
        "gpu_support": value("GPU support"),
        "cuda_runtime": value("CUDA runtime"),
        "cuda_compiler_flags": cuda_flags or None,
        "cuda_native_sm": sorted({int(arch) for kind, arch in cuda_targets if kind == "sm"}),
        "cuda_ptx_compute": sorted(
            {int(arch) for kind, arch in cuda_targets if kind == "compute"}
        ),
    }


def _copy_runtime_source(source_root: Path, destination: Path) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    for directory in (
        "crosspargen",
        "pe_cc_smoke",
        "xpoly_mainline",
        "configs",
        "scripts",
    ):
        source = source_root / directory
        if not source.is_dir():
            raise RuntimeError(f"Required runtime source directory is missing: {source}")
        shutil.copytree(
            source,
            destination / directory,
            ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo"),
        )
    for name in ("pyproject.toml", "README.md"):
        source = source_root / name
        if source.is_file():
            shutil.copy2(source, destination / name)


def _source_revision_metadata(source_root: Path) -> dict[str, Any]:
    def run_git(*args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["git", "-C", str(source_root), *args],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )

    revision = run_git("rev-parse", "HEAD")
    if revision.returncode != 0:
        return {
            "available": False,
            "commit": None,
            "short_commit": None,
            "tracked_worktree_dirty": None,
            "reason": revision.stderr.strip() or "git_revision_unavailable",
        }
    commit = revision.stdout.strip()
    status = run_git("status", "--porcelain", "--untracked-files=no")
    return {
        "available": True,
        "commit": commit,
        "short_commit": commit[:7],
        "tracked_worktree_dirty": bool(status.stdout.strip()),
        "status_probe_returncode": status.returncode,
    }


def _install_script() -> str:
    return r'''#!/usr/bin/env bash
set -euo pipefail

bundle_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
runtime_requested="${1:-$bundle_root/runtime}"
mkdir -p "$runtime_requested"
runtime_root="$(cd "$runtime_requested" && pwd -P)"
marker="$runtime_root/.crosspargen_bundle_installed"

command -v tar >/dev/null 2>&1 || { echo "CrossParGen: tar is required" >&2; exit 2; }
command -v sha256sum >/dev/null 2>&1 || { echo "CrossParGen: sha256sum is required" >&2; exit 2; }

cd "$bundle_root"
sha256sum --check checksums.sha256

if [[ -f "$marker" ]] && cmp -s bundle_manifest.json "$marker"; then
  echo "CrossParGen: bundle is already installed at $runtime_root"
  exit 0
fi

mkdir -p "$runtime_root/envs"
for item in main:crosspargen-main.tar.gz qm:crosspargen-qm.tar.gz lammps:crosspargen-lammps.tar.gz; do
  name="${item%%:*}"
  archive="${item#*:}"
  prefix="$runtime_root/envs/$name"
  rm -rf "$prefix"
  mkdir -p "$prefix"
  tar -xzf "$bundle_root/envs/$archive" -C "$prefix"
  if [[ ! -x "$prefix/bin/conda-unpack" ]]; then
    echo "CrossParGen: conda-unpack missing after extracting $archive" >&2
    exit 2
  fi
  "$prefix/bin/conda-unpack"
done

cp bundle_manifest.json "$marker"
printf '%s\n' "$runtime_root" > "$bundle_root/.runtime_path"
echo "CrossParGen: installed relocatable environments at $runtime_root"
echo "CrossParGen: next run: source $bundle_root/activate_crosspargen.sh"
'''


def _activation_script() -> str:
    return r'''#!/usr/bin/env bash

_xpoly_bundle_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${CROSSPARGEN_BUNDLE_RUNTIME:-}" ]]; then
  _xpoly_runtime="$CROSSPARGEN_BUNDLE_RUNTIME"
elif [[ -f "$_xpoly_bundle_root/.runtime_path" ]]; then
  _xpoly_runtime_recorded="$(cat "$_xpoly_bundle_root/.runtime_path")"
  case "$_xpoly_runtime_recorded" in
    /*) _xpoly_runtime="$_xpoly_runtime_recorded" ;;
    *) _xpoly_runtime="$(cd "$_xpoly_bundle_root/$_xpoly_runtime_recorded" && pwd -P)" ;;
  esac
else
  _xpoly_runtime="$_xpoly_bundle_root/runtime"
fi

_xpoly_main="$_xpoly_runtime/envs/main"
_crosspargen_qm="$_xpoly_runtime/envs/qm"
_xpoly_lammps="$_xpoly_runtime/envs/lammps"

if [[ ! -x "$_xpoly_main/bin/python" ]]; then
  echo "CrossParGen: bundle is not installed; run $_xpoly_bundle_root/install_on_server.sh" >&2
  return 2 2>/dev/null || exit 2
fi

if [[ -n "${CROSSPARGEN_CUDA_MODULE:-}" ]]; then
  if ! type module >/dev/null 2>&1; then
    for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /shared/opt/lmod/lmod/init/bash; do
      if [[ -r "$init" ]]; then source "$init"; break; fi
    done
  fi
  if ! type module >/dev/null 2>&1; then
    echo "CrossParGen: CROSSPARGEN_CUDA_MODULE is set but the module command is unavailable" >&2
    return 2 2>/dev/null || exit 2
  fi
  module load "$CROSSPARGEN_CUDA_MODULE"
fi

# Conda-pack activation legitimately probes unset variables and may run a
# failing `type deactivate` before inspecting its status. Preserve the caller's
# strict-shell policy while allowing those probes to complete.
_xpoly_restore_nounset=0
case "$-" in
  *u*) _xpoly_restore_nounset=1; set +u ;;
esac
_xpoly_restore_errexit=0
case "$-" in
  *e*) _xpoly_restore_errexit=1; set +e ;;
esac
_xpoly_saved_err_trap="$(trap -p ERR || true)"
trap - ERR
# conda-pack rewrites this activation script to the server-side prefix.
source "$_xpoly_main/bin/activate"
_xpoly_activate_status="$?"
if [[ "$_xpoly_restore_nounset" == "1" ]]; then set -u; fi
if [[ -n "$_xpoly_saved_err_trap" ]]; then
  eval "$_xpoly_saved_err_trap"
else
  trap - ERR
fi
if [[ "$_xpoly_restore_errexit" == "1" ]]; then set -e; fi
if [[ "$_xpoly_activate_status" != "0" ]]; then
  return "$_xpoly_activate_status" 2>/dev/null || exit "$_xpoly_activate_status"
fi
export PYTHONNOUSERSITE=1
export PYTHONPATH="$_xpoly_bundle_root/app${PYTHONPATH:+:$PYTHONPATH}"
export CROSSPARGEN_BUNDLE_ROOT="$_xpoly_bundle_root"
export CROSSPARGEN_BUNDLE_RUNTIME="$_xpoly_runtime"
export CROSSPARGEN_GMX="${CROSSPARGEN_SERVER_GMX:-$_xpoly_main/bin/gmx}"
export CROSSPARGEN_QM_PREFIX="$_crosspargen_qm"
export CROSSPARGEN_QM_PYTHON="$_crosspargen_qm/bin/python"
export CROSSPARGEN_XTB="$_crosspargen_qm/bin/xtb"
export CROSSPARGEN_LAMMPS_PREFIX="$_xpoly_lammps"
unset CROSSPARGEN_LAMMPS CROSSPARGEN_MPIEXEC

unset _xpoly_bundle_root _xpoly_runtime _xpoly_runtime_recorded _xpoly_main _crosspargen_qm _xpoly_lammps
unset _xpoly_restore_nounset _xpoly_restore_errexit _xpoly_saved_err_trap _xpoly_activate_status
'''


def _slurm_script() -> str:
    return r'''#!/usr/bin/env bash
#SBATCH --job-name=CrossParGen
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --signal=B:USR1@300
#SBATCH --output=slurm_logs/%x_%j.out
#SBATCH --error=slurm_logs/%x_%j.err

set -euo pipefail

bundle_root_requested="${1:-${CROSSPARGEN_BUNDLE_ROOT:-}}"
if [[ -z "$bundle_root_requested" ]]; then
  echo "CrossParGen: bundle path was not passed into the Slurm job" >&2
  echo "CrossParGen: submit with the bundle's submit_crosspargen_job.sh wrapper" >&2
  exit 2
fi
source_bundle_root="$(cd "$bundle_root_requested" && pwd -P)"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"

command -v setsid >/dev/null 2>&1 || {
  echo "CrossParGen: setsid is required for reliable Slurm signal handling" >&2
  exit 2
}
command -v rsync >/dev/null 2>&1 || {
  echo "CrossParGen: rsync is required for transactional Slurm workspaces" >&2
  exit 2
}

persistent_job_dir="${2:-${CROSSPARGEN_JOB_DIR:-${SLURM_SUBMIT_DIR:-}}}"
if [[ -z "$persistent_job_dir" ]]; then
  echo "CrossParGen: set CROSSPARGEN_JOB_DIR or submit from a persistent job directory" >&2
  exit 2
fi
persistent_job_dir="$(cd "$persistent_job_dir" && pwd -P)"
if [[ "$persistent_job_dir" == "$source_bundle_root" ]]; then
  echo "CrossParGen: submit from a separate persistent job directory, not the bundle directory" >&2
  exit 2
fi

persistent_job_script="${CROSSPARGEN_JOB_SCRIPT:-$persistent_job_dir/job_command.sh}"
if [[ ! -f "$persistent_job_script" ]]; then
  echo "CrossParGen: job command file not found: $persistent_job_script" >&2
  exit 2
fi
persistent_job_script="$(cd "$(dirname "$persistent_job_script")" && pwd -P)/$(basename "$persistent_job_script")"
case "$persistent_job_script" in
  "$persistent_job_dir"/*) ;;
  *)
    echo "CrossParGen: CROSSPARGEN_JOB_SCRIPT must be inside CROSSPARGEN_JOB_DIR" >&2
    exit 2
    ;;
esac
job_script_relative="${persistent_job_script#"$persistent_job_dir"/}"

# Every Slurm job uses the same private-workspace lifecycle. The site controls
# only where that workspace lives; scientific commands and recovery semantics
# do not change between shared-storage and all-local clusters.
workspace_parent_source=""
if [[ -n "${CROSSPARGEN_SCRATCH_ROOT:-}" ]]; then
  workspace_parent="$CROSSPARGEN_SCRATCH_ROOT"
  workspace_parent_source="CROSSPARGEN_SCRATCH_ROOT"
elif [[ -n "${SLURM_TMPDIR:-}" ]]; then
  workspace_parent="$SLURM_TMPDIR"
  workspace_parent_source="SLURM_TMPDIR"
elif mkdir -p "/scratch/${USER}" 2>/dev/null && [[ -w "/scratch/${USER}" ]]; then
  workspace_parent="/scratch/${USER}"
  workspace_parent_source="/scratch/USER"
else
  workspace_parent="${TMPDIR:-/tmp}"
  workspace_parent_source="TMPDIR_or_tmp"
fi
mkdir -p "$workspace_parent"
workspace_parent="$(cd "$workspace_parent" && pwd -P)"
if [[ ! -w "$workspace_parent" ]]; then
  echo "CrossParGen: Slurm workspace root is not writable: $workspace_parent" >&2
  exit 2
fi

export CROSSPARGEN_PERSISTENT_JOB_DIR="$persistent_job_dir"
workspace_root="$(mktemp -d -p "$workspace_parent" "CrossParGen-${SLURM_JOB_ID:-manual}.XXXXXX")"
workspace_bundle_root="$workspace_root/crosspargen-slurm-bundle"
workspace_runtime="$workspace_root/runtime"
work_dir="$workspace_root/work"
workspace_tmp="$workspace_root/tmp"
mkdir -p "$work_dir" "$workspace_tmp"
export CROSSPARGEN_SCRATCH_JOB_DIR="$work_dir"
export CROSSPARGEN_WORK_JOB_DIR="$work_dir"
export TMPDIR="$workspace_tmp"

sync_back() {
  local status="$?"
  trap - EXIT HUP INT TERM USR1
  echo "CrossParGen: synchronizing workspace results back to $persistent_job_dir"
  if ! rsync -a --partial --exclude=/slurm_logs/ "$work_dir/" "$persistent_job_dir/"; then
    echo "CrossParGen: result synchronization failed; retained workspace at $workspace_root" >&2
    exit 74
  fi
  case "$workspace_root" in
    "$workspace_parent"/CrossParGen-*)
      if ! rm -rf -- "$workspace_root"; then
        echo "CrossParGen: workspace cleanup failed; retained remainder at $workspace_root" >&2
        [[ "$status" -eq 0 ]] && status=75
      fi
      ;;
    *) echo "CrossParGen: refusing to remove unexpected workspace path: $workspace_root" >&2 ;;
  esac
  exit "$status"
}

child_pid=""
stop_child() {
  local status="$1"
  local reason="$2"
  local grace_seconds="${CROSSPARGEN_STOP_GRACE_SECONDS:-120}"
  local elapsed=0
  trap - HUP INT TERM USR1
  case "$grace_seconds" in
    ''|*[!0-9]*)
      echo "CrossParGen: CROSSPARGEN_STOP_GRACE_SECONDS must be a non-negative integer" >&2
      grace_seconds=120
      ;;
  esac
  if [[ -n "$child_pid" ]] && kill -0 "$child_pid" 2>/dev/null; then
    echo "CrossParGen: received $reason; asking computation process group to stop"
    kill -TERM -- "-$child_pid" 2>/dev/null || true
    while kill -0 "$child_pid" 2>/dev/null && [[ "$elapsed" -lt "$grace_seconds" ]]; do
      sleep 1
      elapsed=$((elapsed + 1))
    done
    if kill -0 "$child_pid" 2>/dev/null; then
      echo "CrossParGen: child did not stop within ${grace_seconds}s; sending KILL" >&2
      kill -KILL -- "-$child_pid" 2>/dev/null || true
    fi
    wait "$child_pid" 2>/dev/null || true
  fi
  exit "$status"
}

trap sync_back EXIT
trap 'stop_child 129 HUP' HUP
trap 'stop_child 130 INT' INT
trap 'stop_child 143 TERM' TERM
trap 'stop_child 99 USR1' USR1

echo "CrossParGen: source bundle directory: $source_bundle_root"
echo "CrossParGen: persistent job directory: $persistent_job_dir"
echo "CrossParGen: private job workspace: $workspace_root"
echo "CrossParGen: workspace root source: $workspace_parent_source"
echo "CrossParGen: staging bundle in the private job workspace"
mkdir -p "$workspace_bundle_root"
rsync -a --partial "$source_bundle_root/" "$workspace_bundle_root/"

echo "CrossParGen: installing bundle runtime in the private job workspace"
export CROSSPARGEN_BUNDLE_RUNTIME="$workspace_runtime"
bash "$workspace_bundle_root/install_on_server.sh" "$workspace_runtime"
source "$workspace_bundle_root/activate_crosspargen.sh"

if [[ "$CROSSPARGEN_BUNDLE_ROOT" != "$workspace_bundle_root" ]]; then
  echo "CrossParGen: workspace bundle activation resolved an unexpected root: $CROSSPARGEN_BUNDLE_ROOT" >&2
  exit 2
fi
if [[ "$CONDA_PREFIX" != "$workspace_runtime/envs/main" ]]; then
  echo "CrossParGen: workspace activation resolved an unexpected main environment: $CONDA_PREFIX" >&2
  exit 2
fi

echo "CrossParGen: staging persistent job data in the private job workspace"
rsync -a --partial --exclude=/slurm_logs/ "$persistent_job_dir/" "$work_dir/"

mkdir -p "$work_dir/job_audits"
printf '%s\n' \
  "workspace_lifecycle=transactional_private_workspace_v1" \
  "workspace_parent_source=$workspace_parent_source" \
  "workspace_parent=$workspace_parent" \
  "workspace_root=$workspace_root" \
  "source_bundle=$source_bundle_root" \
  "workspace_bundle=$workspace_bundle_root" \
  "active_bundle=$CROSSPARGEN_BUNDLE_ROOT" \
  "active_runtime=$CROSSPARGEN_BUNDLE_RUNTIME" \
  "work_dir=$work_dir" \
  "persistent_job_dir=$persistent_job_dir" \
  "exit_sync=rsync_then_remove_workspace" \
  > "$work_dir/job_audits/slurm-workspace-${SLURM_JOB_ID:-manual}.txt"

"$CONDA_PREFIX/bin/python" -m crosspargen.cli doctor \
  --profile auto-dry2d \
  --require-managed-env-tools \
  --strict \
  --out "$work_dir/job_audits/doctor-${SLURM_JOB_ID:-manual}.json"

if [[ "${CROSSPARGEN_REQUIRE_GPU:-1}" == "1" ]]; then
  gpu_doctor_profile="${CROSSPARGEN_GPU_DOCTOR_PROFILE:-gromacs-gpu-dry2d}"
  case "$gpu_doctor_profile" in
    gromacs-gpu-dry2d|gpu-dry2d) ;;
    *)
      echo "CrossParGen: unsupported CROSSPARGEN_GPU_DOCTOR_PROFILE: $gpu_doctor_profile" >&2
      exit 2
      ;;
  esac
  "$CONDA_PREFIX/bin/python" -m crosspargen.cli doctor \
    --profile "$gpu_doctor_profile" \
    --require-managed-env-tools \
    --strict \
    --out "$work_dir/job_audits/gpu-doctor-${SLURM_JOB_ID:-manual}.json"
elif [[ "${CROSSPARGEN_REQUIRE_GPU}" != "0" ]]; then
  echo "CrossParGen: CROSSPARGEN_REQUIRE_GPU must be 0 or 1" >&2
  exit 2
fi

cd "$work_dir"
setsid bash "$work_dir/$job_script_relative" &
child_pid="$!"
wait "$child_pid"
child_pid=""
'''


def _submission_wrapper() -> str:
    return r'''#!/usr/bin/env bash
set -euo pipefail

bundle_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
job_dir="${1:-$PWD}"
if [[ "$#" -gt 0 ]]; then shift; fi
job_dir="$(cd "$job_dir" && pwd -P)"

if [[ "$job_dir" == "$bundle_root" ]]; then
  echo "CrossParGen: use a separate persistent job directory, not the bundle directory" >&2
  exit 2
fi
if [[ ! -f "$job_dir/job_command.sh" ]]; then
  echo "CrossParGen: missing job command file: $job_dir/job_command.sh" >&2
  exit 2
fi
mkdir -p "$job_dir/slurm_logs"

compute_bundle_root="${CROSSPARGEN_COMPUTE_BUNDLE_ROOT:-$bundle_root}"
compute_job_dir="${CROSSPARGEN_COMPUTE_JOB_DIR:-$job_dir}"
case "$compute_bundle_root" in
  /*) ;;
  *) echo "CrossParGen: compute-node bundle path must be absolute" >&2; exit 2 ;;
esac
case "$compute_job_dir" in
  /*) ;;
  *) echo "CrossParGen: compute-node job path must be absolute" >&2; exit 2 ;;
esac

cd "$job_dir"
exec sbatch \
  --chdir="$compute_job_dir" \
  "$@" \
  "$bundle_root/submit_crosspargen.slurm" \
  "$compute_bundle_root" \
  "$compute_job_dir"
'''


def _cancellation_wrapper() -> str:
    return r'''#!/usr/bin/env bash
set -euo pipefail

job_id="${1:-}"
if [[ -z "$job_id" || "$job_id" == -* ]]; then
  echo "Usage: $0 SLURM_JOB_ID" >&2
  exit 2
fi
command -v scancel >/dev/null 2>&1 || {
  echo "CrossParGen: scancel is required" >&2
  exit 2
}

# Signal only the batch shell. Its USR1 handler terminates the computation
# process group, synchronizes work back to persistent storage, and removes the
# private job workspace only after synchronization succeeds.
scancel --batch --signal=USR1 "$job_id"
echo "CrossParGen: requested checkpoint-and-sync cancellation for Slurm job $job_id"
echo "CrossParGen: wait for the job to leave the queue before inspecting final outputs"
'''


def _job_command_script() -> str:
    return r'''#!/usr/bin/env bash
set -euo pipefail

# Replace this example with the same crosspargen command used locally.
# Use paths relative to this private job workspace. The Slurm wrapper selects
# its site-appropriate temporary root and synchronizes every result back to the
# persistent submission directory, including after a handled termination.
# If the bundle has a CUDA-linked LAMMPS executable but no verified GPU soft
# style or separate CPU-only executable, request --lammps-acceleration cpu
# explicitly. Auto mode fails closed instead of silently using that binary as
# a CPU fallback. GROMACS can still use the allocated GPU independently.
crosspargen doctor \
  --profile auto-dry2d \
  --require-managed-env-tools \
  --strict \
  --out ./job_audits/job-command-doctor.json
'''


def _bundle_readme() -> str:
    return r'''# CrossParGen Slurm bundle

This archive contains relocatable copies of the validated CrossParGen main, QM, and
LAMMPS Conda environments. The target server does not need Conda or internet
access.

## Server installation

```bash
tar -xf crosspargen-slurm-bundle.tar
cd crosspargen-slurm-bundle
bash install_on_server.sh /shared/path/crosspargen-runtime
source activate_crosspargen.sh
crosspargen doctor --profile auto-dry2d --require-managed-env-tools --strict
```

Create a separate persistent job directory, copy `job_command.sh` there, edit
it, and submit the bundle template from that directory. Every batch job uses
the same transactional private-workspace lifecycle. The wrapper selects the
workspace root from a site setting, `SLURM_TMPDIR`, writable `/scratch/$USER`,
or the system temporary directory, in that order. It stages the complete
bundle, its unpacked runtime, and the job directory below one unique tree.
Only the scientific `work/` subtree is copied back; the reproducible
bundle/runtime copies are deleted after a successful sync. Slurm stdout and
stderr remain under the persistent job
directory's `slurm_logs/` directory, which is excluded from staging and
synchronization so the active log files are never replaced by exit-time
`rsync`:

```bash
mkdir -p /store/users/$USER/crosspargen-jobs/system181
cp job_command.sh /store/users/$USER/crosspargen-jobs/system181/
"$CROSSPARGEN_BUNDLE_ROOT/submit_crosspargen_job.sh" \
  /store/users/$USER/crosspargen-jobs/system181
```

For a user-requested cancellation, use the included graceful wrapper instead
of a plain `scancel`:

```bash
"$CROSSPARGEN_BUNDLE_ROOT/cancel_crosspargen_job.sh" JOB_ID
```

Normal completion, command failure, `HUP`, `INT`, `TERM`, and `USR1` all run the
same final synchronization. If synchronization fails, the workspace tree is
retained and the job exits with status 74. No shell cleanup can run after an
untrappable `SIGKILL`, compute-node failure, or filesystem outage.

When the submit host and compute nodes mount the same filesystem under
different prefixes, keep the first argument in the submit-host view and set
the compute-node views explicitly. For example:

```bash
CROSSPARGEN_COMPUTE_BUNDLE_ROOT=/store/users/$USER/path/to/crosspargen-slurm-bundle \
CROSSPARGEN_COMPUTE_JOB_DIR=/store/users/$USER/crosspargen-jobs/system181 \
  /scratch/shared/$USER/path/to/crosspargen-slurm-bundle/submit_crosspargen_job.sh \
  /scratch/shared/$USER/crosspargen-jobs/system181
```

If the cluster requires a CUDA module:

```bash
CROSSPARGEN_CUDA_MODULE=CUDA/12.4 \
  "$CROSSPARGEN_BUNDLE_ROOT/submit_crosspargen_job.sh" \
  /store/users/$USER/crosspargen-jobs/system181
```

The batch template requires a visible GPU and a CUDA-enabled GROMACS build by
default. GROMACS and LAMMPS acceleration are independent. If the bundle has a
CUDA-linked LAMMPS executable but no verified GPU soft style or separate
CPU-only executable, use `--lammps-acceleration cpu`; this applies stage-local
CUDA isolation and keeps the audited multi-rank CPU path while GROMACS uses the
allocated GPU. `auto` deliberately fails closed instead of silently treating a
CUDA-linked executable as a CPU fallback. Set
`CROSSPARGEN_GPU_DOCTOR_PROFILE=gpu-dry2d` only when both GROMACS and LAMMPS
must pass their GPU capability gates. For an intentional CPU-only allocation,
submit with `CROSSPARGEN_REQUIRE_GPU=0` and adjust the Slurm resource lines.

The server must use a compatible x86_64 Linux/glibc platform, support the SIMD
instruction set recorded in `bundle_manifest.json`, and have an NVIDIA driver
new enough for the bundled CUDA 12 binaries. Run the included doctor on
an allocated compute node before production work. A login node without a GPU
is not sufficient for the GPU probe.

For mixed RTX 4090/5090 nodes, inspect `gromacs_build.cuda_native_sm` in
`bundle_manifest.json`: it should include both 89 and 120. CUDA support in
`gmx --version` alone does not prove this. On each GPU type, run a short
`gmx mdrun -s INPUT.tpr -deffnm gpu-smoke -nsteps 10 -nb gpu -pme cpu
-bonded cpu -ntmpi 1 -ntomp 2` in a scratch directory before production.

LigParGen/BOSS and ORCA are not bundled. They are licensed or separately
managed tools. Either create the force-field package locally before upload, or
install/configure those tools separately on the server. User run directories
and chemistry inputs are also intentionally excluded.
'''


def _write_executable(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)


def create_slurm_bundle(
    *,
    out: Path,
    source_root: Path,
    main_prefix: Path | None = None,
    qm_prefix: Path | None = None,
    lammps_prefix: Path | None = None,
    conda_pack: str | None = None,
    force: bool = False,
    environment: dict[str, str] | None = None,
    pack_environment: Callable[[str, Path, Path], None] = _pack_environment,
) -> dict[str, Any]:
    out = out.expanduser().resolve()
    source_root = source_root.expanduser().resolve()
    if out.exists() and not force:
        raise FileExistsError(f"Output already exists (use --force): {out}")
    if not source_root.is_dir():
        raise RuntimeError(f"CrossParGen source root does not exist: {source_root}")

    prefixes = _resolve_prefixes(
        main_prefix=main_prefix,
        qm_prefix=qm_prefix,
        lammps_prefix=lammps_prefix,
        environment=environment,
    )
    _validate_prefixes(prefixes)
    pack_executable = _conda_pack_executable(conda_pack)
    gromacs = _gromacs_build_metadata(prefixes["main"] / "bin" / "gmx")
    source_revision = _source_revision_metadata(source_root)
    if gromacs["returncode"] != 0:
        raise RuntimeError(
            "The main environment GROMACS executable failed its local "
            "pre-packaging probe. Run CrossParGen doctor before creating a bundle."
        )
    out.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix=".crosspargen-slurm-bundle-", dir=out.parent) as temp:
        payload = Path(temp) / "crosspargen-slurm-bundle"
        archive_dir = payload / "envs"
        archive_dir.mkdir(parents=True)

        archive_records: dict[str, dict[str, Any]] = {}
        for key, filename in ENVIRONMENT_ARCHIVES.items():
            destination = archive_dir / filename
            pack_environment(pack_executable, prefixes[key], destination)
            archive_records[key] = {
                "source_prefix": str(prefixes[key]),
                "archive": f"envs/{filename}",
                "size_bytes": destination.stat().st_size,
                "sha256": _sha256(destination),
            }

        _copy_runtime_source(source_root, payload / "app")
        _write_executable(payload / "install_on_server.sh", _install_script())
        _write_executable(payload / "activate_crosspargen.sh", _activation_script())
        _write_executable(payload / "submit_crosspargen.slurm", _slurm_script())
        _write_executable(payload / "submit_crosspargen_job.sh", _submission_wrapper())
        _write_executable(
            payload / "cancel_crosspargen_job.sh", _cancellation_wrapper()
        )
        _write_executable(payload / "job_command.sh", _job_command_script())
        (payload / "README_SLURM.md").write_text(_bundle_readme(), encoding="utf-8")

        manifest = {
            "schema_version": 1,
            "created_at": utc_timestamp(),
            "crosspargen_version": __version__,
            "source_root": str(source_root),
            "source_revision": source_revision,
            "build_host": platform.node(),
            "build_platform": platform.platform(),
            "machine": platform.machine(),
            "libc": list(platform.libc_ver()),
            "python_version": platform.python_version(),
            "gromacs_build": gromacs,
            "environments": archive_records,
            "server_requirements": {
                "architecture": platform.machine(),
                "compatible_linux_glibc": True,
                "gromacs_simd": gromacs.get("simd"),
                "slurm": True,
                "conda_required": False,
                "internet_required": False,
                "nvidia_driver_for_gpu_paths": True,
            },
            "excluded": [
                "user run directories",
                "LigParGen/BOSS",
                "ORCA",
                "historical validation artifacts",
            ],
        }
        write_json(payload / "bundle_manifest.json", manifest)
        checksum_lines = [
            f"{record['sha256']}  {record['archive']}"
            for record in archive_records.values()
        ]
        (payload / "checksums.sha256").write_text(
            "\n".join(checksum_lines) + "\n", encoding="utf-8"
        )

        mode = "w:gz" if out.name.endswith((".tar.gz", ".tgz")) else "w"
        with tarfile.open(out, mode) as handle:
            handle.add(payload, arcname=payload.name)

    result = {
        "success": True,
        "bundle": str(out),
        "bundle_size_bytes": out.stat().st_size,
        "bundle_sha256": _sha256(out),
        "environments": archive_records,
        "server_install_command": "bash install_on_server.sh /shared/path/crosspargen-runtime",
        "slurm_submit_command": "sbatch submit_crosspargen.slurm",
    }
    write_json(Path(str(out) + ".audit.json"), result)
    return result
