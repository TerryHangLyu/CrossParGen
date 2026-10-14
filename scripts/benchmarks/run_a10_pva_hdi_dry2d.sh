#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
WORK_ROOT="${A10_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A10_PVA_HDI_SIMPLIFIED}"
PACKAGE_ARCHIVE="${WORK_ROOT}/A10_PVA_HDI_LIGPARGEN_RESP.cpgpkg"
MEMBRANE_ROOT="${WORK_ROOT}/dry2d_10nm"
RUN_DIR="${MEMBRANE_ROOT}/run"
RUNTIME_HELPER="${SCRIPT_DIR}/forcefield_worker_runtime.sh"

source "${RUNTIME_HELPER}"
benchmark_prepare_worker "${WORK_ROOT}" "a10_dry2d"
benchmark_require_file "${CONDA_ROOT}/etc/profile.d/conda.sh" "Conda initialization"
source "${CONDA_ROOT}/etc/profile.d/conda.sh"
conda activate "${ENV_NAME}"

export PYTHONNOUSERSITE=1
export PYTHONPATH="${REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"

benchmark_require_file "${PACKAGE_ARCHIVE}" "validated A10 chemistry package"
mkdir -p "${MEMBRANE_ROOT}"

python -m crosspargen.cli package-validate \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  2>&1 | tee "${MEMBRANE_ROOT}/package_validate.log"

{
  printf 'model=A10-derived pure-PVA/HDI surrogate\n'
  printf 'fidelity_notice=not the source 85-percent-hydrolyzed vinyl-alcohol/vinyl-acetate copolymer\n'
  printf 'crosspargen_git_commit='
  git -C "${REPO_ROOT}" rev-parse HEAD
  printf 'chemistry_package_sha256='
  sha256sum "${PACKAGE_ARCHIVE}" | awk '{print $1}'
  printf 'chains=10\n'
  printf 'cus_per_chain=150\n'
  printf 'crosslinks=120\n'
  printf 'box_height_nm=10.0\n'
  printf 'invoked_at=%s\n' "$(date --iso-8601=seconds)"
} > "${MEMBRANE_ROOT}/model_contract_provenance.txt"

benchmark_write_status "running" \
  "executing or resuming complete A10 10 nm dry2d-build"

crosspargen dry2d-build \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  --run-dir "${RUN_DIR}" \
  --system-label A10_PURE_PVA_HDI_C10_CU150_XL120_H10NM \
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
  2>&1 | tee -a "${MEMBRANE_ROOT}/crosspargen.console.log"

benchmark_complete_worker "completed or resumed dry2d run=${RUN_DIR}"
printf 'A10 10 nm dry2d membrane completed: %s\n' "${RUN_DIR}"
