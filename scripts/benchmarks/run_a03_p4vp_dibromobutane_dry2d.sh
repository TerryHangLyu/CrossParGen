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

source "${CONDA_ROOT}/etc/profile.d/conda.sh"
conda activate "${ENV_NAME}"

export PYTHONNOUSERSITE=1
export PYTHONPATH="${REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"

[[ -f "${PACKAGE_ARCHIVE}" ]] || {
  echo "ERROR: A03 chemistry package was not produced: ${PACKAGE_ARCHIVE}" >&2
  exit 2
}

mkdir -p "${MEMBRANE_ROOT}"

crosspargen package-validate \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  2>&1 | tee "${MEMBRANE_ROOT}/package_validate.log"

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
  --lammps-acceleration auto \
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
