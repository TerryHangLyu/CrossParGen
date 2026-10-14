#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
WORK_ROOT="${A31_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB}"
PACKAGE_DIR="${WORK_ROOT}/chemistry_work_ssb_primary_v1"
PACKAGE_ARCHIVE="${WORK_ROOT}/A31_PEI_EGDE_SSB_LIGPARGEN_RESP.cpgpkg"
RUNTIME_HELPER="${SCRIPT_DIR}/forcefield_worker_runtime.sh"

source "${RUNTIME_HELPER}"
benchmark_prepare_worker "${WORK_ROOT}" "a31_forcefield"
benchmark_require_file "${CONDA_ROOT}/etc/profile.d/conda.sh" "Conda initialization"
source "${CONDA_ROOT}/etc/profile.d/conda.sh"
conda activate "${ENV_NAME}"

export PYTHONNOUSERSITE=1
export PYTHONPATH="${REPO_ROOT}${PYTHONPATH:+:${PYTHONPATH}}"
export BOSSdir="${BOSSdir:-/home/terry/Desktop/Software/boss}"

LIGPARGEN_COMMAND="${CROSSPARGEN_LIGPARGEN:-${CONDA_ROOT}/envs/ligpargen/bin/ligpargen}"
QM_PYTHON="${CROSSPARGEN_QM_PYTHON:-${CONDA_ROOT}/envs/xpoly-gpu/bin/xpoly-qm-python}"
XTB_COMMAND="${CROSSPARGEN_XTB:-${CONDA_ROOT}/envs/xpoly-qm/bin/xtb}"
RESP_NPROCS="${CROSSPARGEN_RESP_NPROCS:-8}"

if [[ -f "${PACKAGE_ARCHIVE}" ]]; then
  python -m crosspargen.cli package-validate \
    --chemistry-package "${PACKAGE_ARCHIVE}"
  benchmark_complete_worker "reused validated package=${PACKAGE_ARCHIVE}"
  printf 'A31 force-field package already exists and is valid: %s\n' \
    "${PACKAGE_ARCHIVE}"
  exit 0
fi

benchmark_require_executable "${LIGPARGEN_COMMAND}" "LigParGen"
benchmark_require_executable "${QM_PYTHON}" "managed QM Python"
benchmark_require_executable "${XTB_COMMAND}" "xTB"
benchmark_require_directory "${BOSSdir}" "BOSS"

# This is a deterministic S-S-B comb-PEI surrogate, not a unique reconstruction
# of the commercial branched PEI used by Ding et al. (Chemosphere 2020).
# 38 complete S-S-B repeats give 114 CrossParGen CU slots, 152
# ethyleneimine-derived N units, and 38 primary-amine sites per chain.
python -m crosspargen.cli copolymer-input \
  --name A31_SSB_COMB_PEI_EGDE_PRIMARY_BRIDGE \
  --CRU '[*:1]NCC[*:2]' '[*:1]NCC[*:2]' '[*:1]N(CCN)CC[*:2]' \
  --branching-residue '[*:1]N(CCN[*:3])CC[*:2]' \
  --branching-index 2 \
  --crosslinker '[*:1]CC(O)COCCOCC(O)C[*:2]' \
  --CU-charge 0 0 0 \
  --starting-cap H \
  --ending-cap H \
  --crosslinker-charge 0 \
  --chains 10 \
  --cus-per-chain 114 \
  --crosslinks 120 \
  --box-height-nm 10.0 \
  --force-field-backend ligpargen-full \
  --ligpargen-charge-source resp \
  --auto-resp-cap \
  --auto-resp \
  --qm-backend auto \
  --qm-python "${QM_PYTHON}" \
  --xtb "${XTB_COMMAND}" \
  --resp-max-parallel 1 \
  --resp-nprocs "${RESP_NPROCS}" \
  --freq yes \
  --ligpargen-command "${LIGPARGEN_COMMAND}" \
  --ligpargen-bossdir "${BOSSdir}" \
  --portable-package-out "${PACKAGE_ARCHIVE}" \
  --out-dir "${PACKAGE_DIR}"

python -m crosspargen.cli package-validate \
  --chemistry-package "${PACKAGE_ARCHIVE}"
benchmark_complete_worker "validated package=${PACKAGE_ARCHIVE}"
printf 'A31 S-S-B PEI/EGDE force-field package completed: %s\n' \
  "${PACKAGE_ARCHIVE}"
