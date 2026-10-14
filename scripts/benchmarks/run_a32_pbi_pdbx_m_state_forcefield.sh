#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
WORK_ROOT="${A32_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A32_PBI_PDBX_M_STATE}"
PACKAGE_DIR="${WORK_ROOT}/chemistry_work_m_state_n3_v2"
PACKAGE_ARCHIVE="${WORK_ROOT}/A32_M_PBI_PDBX_LIGPARGEN_RESP.cpgpkg"
RUNTIME_HELPER="${SCRIPT_DIR}/forcefield_worker_runtime.sh"

source "${RUNTIME_HELPER}"
benchmark_prepare_worker "${WORK_ROOT}" "a32_m_state_forcefield"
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
  printf 'A32 force-field package already exists and is valid: %s\n' \
    "${PACKAGE_ARCHIVE}"
  exit 0
fi

benchmark_require_executable "${LIGPARGEN_COMMAND}" "LigParGen"
benchmark_require_executable "${QM_PYTHON}" "managed QM Python"
benchmark_require_executable "${XTB_COMMAND}" "xTB"
benchmark_require_directory "${BOSSdir}" "BOSS"

# Simplified A32 benchmark: each m-PBI CRU exposes at most one neutral M-state
# benzimidazole N. The complete para-DBX bridge is neutral and retains no Br-.
python -m crosspargen.cli copolymer-input \
  --name A32_M_PBI_PDBX_NEUTRAL_BRIDGE \
  --CRU '[*:1]c1nc2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2[nH]1' \
  --branching-residue '[*:1]c1n([*:3])c2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2n1' \
  --branching-index 0 \
  --crosslinker '[*:1]Cc1ccc(C[*:2])cc1' \
  --CU-charge 0 \
  --starting-cap H \
  --ending-cap H \
  --crosslinker-charge 0 \
  --chains 10 \
  --cus-per-chain 150 \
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

python -m crosspargen.cli package-validate --chemistry-package "${PACKAGE_ARCHIVE}"
benchmark_complete_worker "validated package=${PACKAGE_ARCHIVE}"
printf 'A32 neutral M-state PBI/p-DBX force-field package completed: %s\n' "${PACKAGE_ARCHIVE}"
