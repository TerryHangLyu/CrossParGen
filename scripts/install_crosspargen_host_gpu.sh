#!/usr/bin/env bash
set -euo pipefail

# A managed installation must not silently import packages from ~/.local.
export PYTHONNOUSERSITE=1

# Compatibility with pre-release installation commands. New variables win.
while IFS= read -r legacy_name; do
  public_name="CROSSPARGEN_${legacy_name#XPOLY_}"
  if [[ -z "${!public_name+x}" ]]; then
    printf -v "$public_name" '%s' "${!legacy_name}"
    export "$public_name"
  fi
done < <(compgen -A variable XPOLY_ || true)

root_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
conda_frontend="${CROSSPARGEN_CONDA_FRONTEND:-conda}"
environment_name="${CROSSPARGEN_ENV_NAME:-crosspargen-gpu}"
lammps_environment_name="crosspargen-lammps"
lammps_environment_file="${CROSSPARGEN_LAMMPS_ENV_FILE:-$root_dir/environment-lammps.yml}"
skip_lammps="${CROSSPARGEN_SKIP_LAMMPS:-0}"
qm_environment_name="${CROSSPARGEN_QM_ENV_NAME:-crosspargen-qm}"
qm_environment_file="${CROSSPARGEN_QM_ENV_FILE:-$root_dir/environment-qm-gpu4pyscf.yml}"
skip_qm="${CROSSPARGEN_SKIP_QM:-0}"
jobs="${CROSSPARGEN_BUILD_JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || printf '1')}"

network_failure_pattern='SSLEOFError|UNEXPECTED_EOF_WHILE_READING|CERTIFICATE_VERIFY_FAILED|CondaSSLError|CondaHTTPError|Connection broken|Connection reset|Connection refused|Network is unreachable|Temporary failure in name resolution|Could not resolve host|Name or service not known|Read timed out|ConnectTimeout|IncompleteRead|retrieval incomplete|incomplete HTTP response|Could not download verified GROMACS|download interrupted'

run_install_step() {
  local label="$1"
  shift
  local diagnostic_log
  local status
  diagnostic_log="$(mktemp "${TMPDIR:-/tmp}/CrossParGen-install.XXXXXX.log")"
  set +e
  "$@" 2>&1 | tee "$diagnostic_log"
  status="${PIPESTATUS[0]}"
  set -e
  if [[ "$status" -ne 0 ]]; then
    if grep -Eiq "$network_failure_pattern" "$diagnostic_log"; then
      echo >&2
      echo "CrossParGen: network interruption detected during: $label" >&2
      echo "CrossParGen: wait until the network connection is stable, then rerun the same installation command." >&2
      echo "CrossParGen: 网络连接中断；待网络恢复通畅后，可重新执行同一安装命令。" >&2
      echo "CrossParGen: existing Conda environments will be updated, and a verified partial GROMACS source download will resume automatically." >&2
      echo "CrossParGen: the installation is not ready until the final doctor reports success=True." >&2
    fi
    rm -f "$diagnostic_log"
    return "$status"
  fi
  rm -f "$diagnostic_log"
}

if ! command -v "$conda_frontend" >/dev/null 2>&1; then
  echo "CrossParGen: '$conda_frontend' was not found; install Conda/mamba first" >&2
  exit 2
fi

if [[ "$skip_lammps" != "0" && "$skip_lammps" != "1" ]]; then
  echo "CrossParGen: CROSSPARGEN_SKIP_LAMMPS must be 0 or 1" >&2
  exit 2
fi
if [[ "$skip_qm" != "0" && "$skip_qm" != "1" ]]; then
  echo "CrossParGen: CROSSPARGEN_SKIP_QM must be 0 or 1" >&2
  exit 2
fi

environment_exists() {
  local name="$1"
  "$conda_frontend" env list --json | \
    python -c 'import json, os, sys; name=sys.argv[1]; data=json.load(sys.stdin); sys.exit(0 if any(os.path.basename(path)==name for path in data["envs"]) else 1)' \
    "$name"
}

create_or_update_environment() {
  local name="$1"
  local definition="$2"
  if environment_exists "$name"; then
    echo "CrossParGen: updating Conda environment '$name'"
    run_install_step \
      "Conda environment update for $name" \
      "$conda_frontend" env update --name "$name" --file "$definition"
  else
    echo "CrossParGen: creating Conda environment '$name'"
    run_install_step \
      "Conda environment creation for $name" \
      "$conda_frontend" env create --name "$name" --file "$definition"
  fi
}

create_or_update_environment \
  "$environment_name" \
  "$root_dir/environment-gpu-host.yml"

"$conda_frontend" run --name "$environment_name" \
  python -m pip install --no-build-isolation --no-deps -e "$root_dir"

prefix="$($conda_frontend run --name "$environment_name" python -c 'import sys; print(sys.prefix)')"

bootstrap_args=(
  --execute
  --prefix "$prefix"
  --jobs "$jobs"
  --out "$root_dir/crosspargen_gromacs_bootstrap.json"
)
if [[ -n "${CROSSPARGEN_GROMACS_MODULE:-}" ]]; then
  bootstrap_args+=(--gromacs-module "$CROSSPARGEN_GROMACS_MODULE")
fi
if [[ -n "${CROSSPARGEN_CUDA_MODULE:-}" ]]; then
  bootstrap_args+=(--cuda-module "$CROSSPARGEN_CUDA_MODULE")
fi
if [[ -n "${CUDA_HOME:-}" ]]; then
  bootstrap_args+=(--cuda-root "$CUDA_HOME")
fi
if [[ "${CROSSPARGEN_FORCE_GROMACS_SOURCE_BUILD:-0}" == "1" ]]; then
  bootstrap_args+=(--force-source-build)
fi

run_install_step \
  "GROMACS discovery/download/build" \
  "$conda_frontend" run --name "$environment_name" \
    crosspargen bootstrap-gromacs "${bootstrap_args[@]}"

gromacs_strategy="$($conda_frontend run --name "$environment_name" \
  python -c 'import json, sys; print(json.load(open(sys.argv[1], encoding="utf-8")).get("strategy") or "")' \
  "$root_dir/crosspargen_gromacs_bootstrap.json")"

doctor_args=(
  --profile auto-dry2d
  --require-managed-env-tools
  --strict
  --out "$root_dir/crosspargen_install_doctor.json"
)
if [[ "$gromacs_strategy" == "reuse_system_gromacs" ]]; then
  # bootstrap-gromacs has already version-probed this executable. It is an
  # intentional installation strategy even though it lives outside Conda.
  doctor_args+=(--allow-system-gmx)
fi

if [[ "$skip_qm" == "0" ]]; then
  if [[ ! -f "$qm_environment_file" ]]; then
    echo "CrossParGen: QM environment file was not found: $qm_environment_file" >&2
    exit 2
  fi
  create_or_update_environment "$qm_environment_name" "$qm_environment_file"
  qm_prefix="$($conda_frontend run --name "$qm_environment_name" python -c 'import sys; print(sys.prefix)')"
  qm_wrapper="$prefix/bin/crosspargen-qm-python"
  {
    printf '%s\n' '#!/usr/bin/env bash' 'set -u'
    if [[ -n "${CROSSPARGEN_CUDA_MODULE:-}" ]]; then
      printf '%s\n' \
        'if ! type module >/dev/null 2>&1; then' \
        '  for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /shared/opt/lmod/lmod/init/bash; do' \
        '    if [[ -r "$init" ]]; then source "$init"; break; fi' \
        '  done' \
        'fi'
      printf 'if type module >/dev/null 2>&1; then module load %q >/dev/null 2>&1 || true; fi\n' "$CROSSPARGEN_CUDA_MODULE"
    elif [[ -n "${CUDA_HOME:-}" ]]; then
      printf 'export PATH=%q:"$PATH"\n' "$CUDA_HOME/bin"
      printf 'export LD_LIBRARY_PATH=%q:"${LD_LIBRARY_PATH:-}"\n' "$CUDA_HOME/lib64"
    fi
    printf 'exec %q "$@"\n' "$qm_prefix/bin/python"
  } > "$qm_wrapper"
  chmod 755 "$qm_wrapper"
  qm_activation="$prefix/etc/conda/activate.d/crosspargen_qm.sh"
  mkdir -p "$(dirname "$qm_activation")"
  {
    printf 'export CROSSPARGEN_QM_PREFIX=%q\n' "$qm_prefix"
    printf 'export CROSSPARGEN_QM_PYTHON=%q\n' "$qm_wrapper"
    printf 'export CROSSPARGEN_XTB=%q\n' "$qm_prefix/bin/xtb"
  } > "$qm_activation"

  "$qm_wrapper" -c 'import pyscf; print("CrossParGen: PySCF CPU fallback ready", pyscf.__version__)'
  set +e
  "$qm_wrapper" -c 'import cupy, gpu4pyscf; print("CrossParGen: GPU4PySCF ready", gpu4pyscf.__version__, "devices", cupy.cuda.runtime.getDeviceCount())'
  qm_gpu_probe_status=$?
  set -e
  if [[ "$qm_gpu_probe_status" -ne 0 ]]; then
    echo "CrossParGen: GPU4PySCF probe failed; installation retains the audited PySCF CPU fallback." >&2
  fi
fi

if [[ "$skip_lammps" == "0" ]]; then
  if [[ ! -f "$lammps_environment_file" ]]; then
    echo "CrossParGen: LAMMPS environment file was not found: $lammps_environment_file" >&2
    exit 2
  fi
  create_or_update_environment \
    "$lammps_environment_name" \
    "$lammps_environment_file"

  # Probe through Conda so the sidecar's matching CUDA/OpenMPI runtime is active.
  "$conda_frontend" run --name "$lammps_environment_name" lmp -h >/dev/null
  "$conda_frontend" run --name "$lammps_environment_name" mpiexec --version >/dev/null

  if [[ "$gromacs_strategy" == "reuse_system_gromacs" ]]; then
    echo "CrossParGen: validating installation with the bootstrap-verified system GROMACS"
  else
    echo "CrossParGen: validating installation with GROMACS managed inside $environment_name"
  fi
  "$conda_frontend" run --name "$environment_name" \
    crosspargen doctor "${doctor_args[@]}"
else
  "$conda_frontend" run --name "$environment_name" \
    crosspargen doctor \
      --profile typing \
      --strict \
      --out "$root_dir/crosspargen_install_doctor.json"
fi

echo
echo "CrossParGen: installation is ready"
echo "  conda activate $environment_name"
if [[ "$skip_qm" == "0" ]]; then
  echo "  QM: xTB + GPU4PySCF/PySCF fallback managed by $qm_environment_name"
else
  echo "  QM installation skipped because CROSSPARGEN_SKIP_QM=1"
fi
if [[ "$skip_lammps" == "0" ]]; then
  echo "  LAMMPS/OpenMPI: managed by $lammps_environment_name"
  if [[ "$gromacs_strategy" == "reuse_system_gromacs" ]]; then
    echo "  GROMACS: bootstrap-verified system installation"
    echo "  crosspargen doctor --profile auto-dry2d --require-managed-env-tools --allow-system-gmx --strict"
  else
    echo "  GROMACS: managed by $environment_name"
    echo "  crosspargen doctor --profile auto-dry2d --require-managed-env-tools --strict"
  fi
else
  echo "  LAMMPS installation skipped because CROSSPARGEN_SKIP_LAMMPS=1"
  echo "  crosspargen doctor --profile typing --strict"
fi
