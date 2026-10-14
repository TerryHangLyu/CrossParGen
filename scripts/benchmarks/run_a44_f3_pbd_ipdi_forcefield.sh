#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
WORK_ROOT="${A44_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE}"
PACKAGE_DIR="${WORK_ROOT}/chemistry_work_f3_sr_cu50_v1"
PACKAGE_ARCHIVE="${WORK_ROOT}/A44_F3_HO_PBD_IPDI_SR_CU50_LIGPARGEN_RESP.cpgpkg"
RUNTIME_HELPER="${SCRIPT_DIR}/forcefield_worker_runtime.sh"

source "${RUNTIME_HELPER}"
benchmark_prepare_worker "${WORK_ROOT}" "a44_f3_forcefield"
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
  printf 'A44-F3 force-field package already exists and is valid: %s\n' \
    "${PACKAGE_ARCHIVE}"
  exit 0
fi

benchmark_require_executable "${LIGPARGEN_COMMAND}" "LigParGen"
benchmark_require_executable "${QM_PYTHON}" "managed QM Python"
benchmark_require_executable "${XTB_COMMAND}" "xTB"
benchmark_require_directory "${BOSSdir}" "BOSS"

# A44-derived F3 surrogate, not the Tow-Maginn 50:50 DHT/THT model.
# The 50-CU trans-1,4-PBD chain has three hydroxymethyl-bearing CUs at
# zero-based positions 8, 24, and 41. Its estimated molar mass is 2796.7 g/mol,
# matching the source model's 2800.69 g/mol mean. Ten chains expose exactly
# 30 primary-OH sites for 15 bifunctional IPDI molecules. The IPDI bridge is
# one explicit S/R representative; the source model used an isomer mixture.
python -m crosspargen.cli copolymer-input \
  --name A44_DERIVED_F3_HO_PBD_IPDI_SR_CU50_SURROGATE \
  --CRU0 '[*:1]C/C=C/C[*:2]' \
  --CRU1 '[*:1]C/C=C(CO)/C[*:2]' \
  --CRU2 '[*:1]C/C=C/C[*:2]' \
  --CRU3 '[*:1]C/C=C(CO)/C[*:2]' \
  --CRU4 '[*:1]C/C=C/C[*:2]' \
  --CRU5 '[*:1]C/C=C(CO)/C[*:2]' \
  --CRU6 '[*:1]C/C=C/C[*:2]' \
  --CRU-repeat 8 1 15 1 16 1 8 \
  --CU-charge0 0 \
  --CU-charge1 0 \
  --CU-charge2 0 \
  --CU-charge3 0 \
  --CU-charge4 0 \
  --CU-charge5 0 \
  --CU-charge6 0 \
  --branching-residue '[*:1]C/C=C(CO[*:3])/C[*:2]' \
  --branching-index0 none \
  --branching-index1 0 \
  --branching-index2 none \
  --branching-index3 0 \
  --branching-index4 none \
  --branching-index5 0 \
  --branching-index6 none \
  --crosslinker '[*:1]C(=O)NC[C@]1(C)C[C@H](NC(=O)[*:2])CC(C)(C)C1' \
  --starting-cap H \
  --ending-cap H \
  --crosslinker-charge 0 \
  --chains 10 \
  --crosslinks 15 \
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
printf 'A44-derived F3 PBD/IPDI force-field package completed: %s\n' \
  "${PACKAGE_ARCHIVE}"
