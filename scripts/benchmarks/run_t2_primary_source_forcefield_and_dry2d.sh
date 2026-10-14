#!/usr/bin/env bash
set -euo pipefail

BENCHMARK_ID="${1:-}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
CONDA_ROOT="${CONDA_ROOT:-/home/terry/Desktop/Software/miniconda3}"
ENV_NAME="${CROSSPARGEN_ENV_NAME:-xpoly-gpu}"
T2_ROOT="${CROSSPARGEN_T2_ROOT:-${REPO_ROOT}/../xpoly_tier2_forcefield_packages}"
RUNTIME_HELPER="${SCRIPT_DIR}/forcefield_worker_runtime.sh"

case "${BENCHMARK_ID}" in
  A01)
    KEY="a01"
    WORK_ROOT="${A01_WORK_ROOT:-${T2_ROOT}/A01_PS_PDCMB_PARA}"
    PACKAGE_DIR="${WORK_ROOT}/chemistry_work_para_site_v1"
    PACKAGE_ARCHIVE="${WORK_ROOT}/A01_PS_PDCMB_PARA_LIGPARGEN_RESP.cpgpkg"
    SYSTEM_LABEL="A01_PS_PDCMB_PARA_C10_CU150_XL120_H10NM"
    SOURCE_DOI="10.1002/pol.1973.170110706"
    MODEL_SCOPE="para-site PS/DCMB chemistry benchmark; not a kinetic regioisomer distribution"
    CHEMISTRY_CONTRACT_VERSION="a01_para_friedel_crafts_v2"
    PRODUCT_STATE="two para PS aryl substitutions joined by the retained DCMB p-xylylene bridge"
    REACTION_ATOM_BALANCE="two PS aromatic H plus two DCMB Cl leave as two HCl"
    CHAINS=10
    CUS_PER_CHAIN=150
    CROSSLINKS=120
    CHEMISTRY_ARGS=(
      --name A01_PS_PDCMB_PARA_COMPLETE_BRIDGE
      --CRU '[*:1]C(c1ccccc1)C[*:2]'
      --branching-residue '[*:1]C(c1ccc([*:3])cc1)C[*:2]'
      --branching-index 0
      --crosslinker '[*:1]Cc1ccc(C[*:2])cc1'
      --CU-charge 0
      --starting-cap H
      --ending-cap H
      --crosslinker-charge 0
    )
    ;;
  A13)
    KEY="a13"
    WORK_ROOT="${A13_WORK_ROOT:-${T2_ROOT}/A13_NEUTRAL_PAA_BDDE}"
    PACKAGE_DIR="${WORK_ROOT}/chemistry_work_neutral_paa_v1"
    PACKAGE_ARCHIVE="${WORK_ROOT}/A13_NEUTRAL_PAA_BDDE_LIGPARGEN_RESP.cpgpkg"
    SYSTEM_LABEL="A13_NEUTRAL_PAA_BDDE_C10_CU150_XL15_H10NM"
    SOURCE_DOI="10.1016/j.reactfunctpolym.2019.05.012"
    MODEL_SCOPE="0%-neutralized PAA/BDDE beta-hydroxy ester benchmark; finite-network crosslink enrichment"
    CHEMISTRY_CONTRACT_VERSION="a13_neutral_paa_bdde_ring_opening_v2"
    PRODUCT_STATE="both BDDE epoxides opened by neutral PAA carboxylic acids to beta-hydroxy esters"
    REACTION_ATOM_BALANCE="no retained-atom loss; two acid H transfer to the two epoxide O atoms"
    CHAINS=10
    CUS_PER_CHAIN=150
    CROSSLINKS=15
    CHEMISTRY_ARGS=(
      --name A13_NEUTRAL_PAA_BDDE_COMPLETE_BRIDGE
      --CRU '[*:1]CC(C(=O)O)[*:2]'
      --branching-residue '[*:1]CC(C(=O)O[*:3])[*:2]'
      --branching-index 0
      --crosslinker '[*:1]CC(O)COCCCCOCC(O)C[*:2]'
      --CU-charge 0
      --starting-cap H
      --ending-cap H
      --crosslinker-charge 0
    )
    ;;
  A19)
    KEY="a19"
    WORK_ROOT="${A19_WORK_ROOT:-${T2_ROOT}/A19_CELLULOSE_BDDE_C6}"
    PACKAGE_DIR="${WORK_ROOT}/chemistry_work_c6_beta14_v2"
    PACKAGE_ARCHIVE="${WORK_ROOT}/A19_CELLULOSE_BDDE_C6_BETA14_V2_LIGPARGEN_RESP.cpgpkg"
    SYSTEM_LABEL="A19_CELLULOSE_BDDE_C6_BETA14_V2_C10_CU180_XL120_H10NM"
    SOURCE_DOI="10.3390/gels10080523"
    MODEL_SCOPE="washed-neutral beta-1,4-cellulose C6-only BDDE surrogate; source reports unresolved C2/C3/C6 participation"
    CHEMISTRY_CONTRACT_VERSION="a19_beta14_cellulose_c6_bdde_ring_opening_v2"
    PRODUCT_STATE="both BDDE epoxides opened at cellulose C6 hydroxyls to neutral beta-hydroxy ethers"
    REACTION_ATOM_BALANCE="no retained-atom loss; two cellulose OH hydrogens transfer to epoxide O atoms"
    CHAINS=10
    CUS_PER_CHAIN=180
    CROSSLINKS=120
    CHEMISTRY_ARGS=(
      --name A19_CELLULOSE_C6_BDDE_COMPLETE_BRIDGE_SURROGATE
      --CRU 'OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@H]1[*:2]'
      --branching-residue '[*:3]OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@H]1[*:2]'
      --branching-index 0
      --crosslinker '[*:1]CC(O)COCCCCOCC(O)C[*:2]'
      --CU-charge 0
      --starting-cap H
      --ending-cap 'O[*]'
      --crosslinker-charge 0
    )
    ;;
  B16)
    KEY="b16"
    WORK_ROOT="${B16_WORK_ROOT:-${T2_ROOT}/B16_SBR_S3_FIGURE_ADDITION}"
    PACKAGE_DIR="${WORK_ROOT}/chemistry_work_figure_addition_v2"
    PACKAGE_ARCHIVE="${WORK_ROOT}/B16_SBR_S3_FIGURE_ADDITION_V2_LIGPARGEN_RESP.cpgpkg"
    SYSTEM_LABEL="B16_SBR_S3_FIGURE_ADDITION_V2_C10_CU100_XL15_H10NM"
    SOURCE_DOI="10.1016/j.polymer.2021.123704"
    MODEL_SCOPE="periodic 10-CU SBR surrogate with figure-consistent trans-1,4 S3 direct addition and implicit H-transfer termination"
    CHEMISTRY_CONTRACT_VERSION="b16_figure_s3_direct_addition_v2"
    PRODUCT_STATE="each S3 end adds to one trans-1,4 C=C carbon and that C=C becomes saturated C-C"
    REACTION_ATOM_BALANCE="effective product state requires one added H per reacted C=C; H-transfer source is not resolved by the paper"
    CHAINS=10
    CUS_PER_CHAIN=100
    CROSSLINKS=15
    CHEMISTRY_ARGS=(
      --name B16_SBR_S3_FIGURE_DIRECT_ADDITION_SURROGATE
      --CRU
      '[*:1]C(c1ccccc1)C[*:2]'
      '[*:1]C/C=C/C[*:2]'
      '[*:1]CC(C=C)[*:2]'
      '[*:1]C/C=C/C[*:2]'
      '[*:1]C/C=C\C[*:2]'
      '[*:1]C/C=C/C[*:2]'
      '[*:1]CC(C=C)[*:2]'
      '[*:1]C/C=C/C[*:2]'
      '[*:1]C/C=C/C[*:2]'
      '[*:1]C/C=C/C[*:2]'
      --branching-residue '[*:1]CC([*:3])CC[*:2]'
      --branching-index 1 3 5 7 8 9
      --crosslinker '[*:1]SSS[*:2]'
      --CU-charge 0 0 0 0 0 0 0 0 0 0
      --starting-cap H
      --ending-cap H
      --crosslinker-charge 0
    )
    ;;
  *)
    echo "Usage: $0 {A01|A13|A19|B16}" >&2
    exit 2
    ;;
esac

MEMBRANE_ROOT="${WORK_ROOT}/dry2d_10nm"
RUN_DIR="${MEMBRANE_ROOT}/run"

source "${RUNTIME_HELPER}"
benchmark_prepare_worker "${WORK_ROOT}" "${KEY}_forcefield_and_dry2d"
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
  benchmark_write_status "validating_forcefield" \
    "revalidating existing immutable ${BENCHMARK_ID} package"
  python -m crosspargen.cli package-validate \
    --chemistry-package "${PACKAGE_ARCHIVE}"
else
  benchmark_write_status "running_forcefield" \
    "building evidence-scoped ${BENCHMARK_ID} chemistry package"
  benchmark_require_executable "${LIGPARGEN_COMMAND}" "LigParGen"
  benchmark_require_executable "${QM_PYTHON}" "managed QM Python"
  benchmark_require_executable "${XTB_COMMAND}" "xTB"
  benchmark_require_directory "${BOSSdir}" "BOSS"

  python -m crosspargen.cli copolymer-input \
    "${CHEMISTRY_ARGS[@]}" \
    --chains "${CHAINS}" \
    --cus-per-chain "${CUS_PER_CHAIN}" \
    --crosslinks "${CROSSLINKS}" \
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
fi

mkdir -p "${MEMBRANE_ROOT}"
{
  printf 'benchmark_id=%s\n' "${BENCHMARK_ID}"
  printf 'source_doi=%s\n' "${SOURCE_DOI}"
  printf 'model_scope=%s\n' "${MODEL_SCOPE}"
  printf 'chemistry_contract_version=%s\n' "${CHEMISTRY_CONTRACT_VERSION}"
  printf 'product_state=%s\n' "${PRODUCT_STATE}"
  printf 'reaction_atom_balance=%s\n' "${REACTION_ATOM_BALANCE}"
  printf 'crosspargen_git_commit='
  git -C "${REPO_ROOT}" rev-parse HEAD
  printf 'chemistry_package_sha256='
  sha256sum "${PACKAGE_ARCHIVE}" | awk '{print $1}'
  printf 'chains=%s\n' "${CHAINS}"
  printf 'cus_per_chain=%s\n' "${CUS_PER_CHAIN}"
  printf 'crosslinks=%s\n' "${CROSSLINKS}"
  printf 'box_height_nm=10.0\n'
  printf 'invoked_at=%s\n' "$(date --iso-8601=seconds)"
} > "${MEMBRANE_ROOT}/model_contract_provenance.txt"

benchmark_write_status "running_dry2d" \
  "package validated; executing or resuming ${BENCHMARK_ID} 10 nm dry2d"

crosspargen dry2d-build \
  --chemistry-package "${PACKAGE_ARCHIVE}" \
  --run-dir "${RUN_DIR}" \
  --system-label "${SYSTEM_LABEL}" \
  --chains "${CHAINS}" \
  --cus-per-chain "${CUS_PER_CHAIN}" \
  --crosslinks "${CROSSLINKS}" \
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

benchmark_complete_worker \
  "validated package=${PACKAGE_ARCHIVE}; completed or resumed dry2d run=${RUN_DIR}"
printf '%s force-field package and 10 nm dry2d completed: %s\n' \
  "${BENCHMARK_ID}" "${RUN_DIR}"
