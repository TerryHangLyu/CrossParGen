#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
WORK_ROOT="${A03_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A03_P4VP_DBB}"
PACKAGE_ARCHIVE="${WORK_ROOT}/A03_P4VP_DBB_LIGPARGEN_RESP.cpgpkg"
MEMBRANE_ROOT="${WORK_ROOT}/dry2d_10nm"
RUN_DIR="${MEMBRANE_ROOT}/run"
STATUS_PATH="${WORK_ROOT}/a03_dry2d.status"

write_status() {
  local state="$1"
  local detail="$2"
  local temporary="${STATUS_PATH}.tmp.$$"
  {
    printf 'state=%s\n' "${state}"
    printf 'detail=%s\n' "${detail}"
    printf 'updated_at=%s\n' "$(date --iso-8601=seconds)"
    printf 'pid=%s\n' "$$"
    printf 'run_dir=%s\n' "${RUN_DIR}"
  } > "${temporary}"
  mv "${temporary}" "${STATUS_PATH}"
}

on_exit() {
  local returncode=$?
  if [[ ${returncode} -eq 0 ]]; then
    write_status completed "clean A03 dry2d-build completed"
  else
    write_status failed "clean A03 dry2d-build exited with status ${returncode}"
  fi
}

trap on_exit EXIT

source "${CONDA_ROOT}/etc/profile.d/conda.sh"
conda activate "${ENV_NAME}"

export PYTHONNOUSERSITE=1
export PYTHONPATH="${REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"

[[ -f "${PACKAGE_ARCHIVE}" ]] || {
  echo "ERROR: A03 chemistry package was not produced: ${PACKAGE_ARCHIVE}" >&2
  exit 2
}

if [[ -e "${MEMBRANE_ROOT}" ]]; then
  echo "ERROR: clean-run target already exists: ${MEMBRANE_ROOT}" >&2
  echo "Refusing to reuse or delete it from inside the production runner." >&2
  exit 2
fi

mkdir -p "${MEMBRANE_ROOT}"
write_status running "validating immutable A03 chemistry package"

{
  printf 'crosspargen_git_commit='
  git -C "${REPO_ROOT}" rev-parse HEAD
  printf 'chemistry_package_sha256='
  sha256sum "${PACKAGE_ARCHIVE}" | awk '{print $1}'
  printf 'started_at=%s\n' "$(date --iso-8601=seconds)"
} > "${MEMBRANE_ROOT}/clean_run_provenance.txt"

crosspargen package-validate \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  2>&1 | tee "${MEMBRANE_ROOT}/package_validate.log"

write_status running "executing complete dry2d-build from an empty run directory"

crosspargen dry2d-build \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  --run-dir "${RUN_DIR}" \
  --system-label A03_P4VP_DBB_DRY2D_C10_XL120_H10NM \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --box-height-nm 10.0 \
  --candidate-index 0 \
  --candidate-count 1 \
  --min-successful-candidates 1 \
  --uniformity-report-only \
  --gromacs-ntomp 8 \
  --lammps-cpu-ranks 8 \
  --lammps-gpu-ranks 1 \
  --lammps-kokkos-threads 1 \
  --lammps-acceleration cpu \
  --annealing-pressure-bar 100 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing \
  --anneal-until-energy-saturated \
  --annealing-min-cycles 3 \
  --annealing-max-cycles 10 \
  --annealing-patience 2 \
  2>&1 | tee "${MEMBRANE_ROOT}/crosspargen.console.log"

printf 'A03 10 nm dry2d membrane completed: %s\n' "${RUN_DIR}"
