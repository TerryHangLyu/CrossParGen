#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 SYSTEM ELIGIBLE_CU_INDICES_CSV RUN_ROOT" >&2
    exit 2
fi

SYSTEM=$1
ELIGIBLE_CSV=$2
RUN_ROOT=$(realpath "$3")
PROJECT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK_ROOT=$(cd "${PROJECT_DIR}/.." && pwd)
SYSTEM_DIR="${RUN_ROOT}/system${SYSTEM}"
PY="${WORK_ROOT}/.conda_xpoly/bin/python"
GMX="/shared/easybuild/software/GROMACS/2024.4-foss-2023b-CUDA-12.4.0/bin/gmx"
V5="${WORK_ROOT}/Algorithms_for_building_2D_membrane/xlink_full_pipeline_v5.py"
SOURCE_PACKAGE="${PROJECT_DIR}/runs/dry2d_integrated_20260815_1_refreshed_20260816/system181/package"
ORDINARY_FF="${PROJECT_DIR}/runs/system181_element_ports_20260819/deduplicated_forcefield/10Q5_SYSTEM181_DEDUP.ff"
PRODUCTION_PACKAGE="${SYSTEM_DIR}/crosslink_package_production"
PRODUCTION_FF="${PRODUCTION_PACKAGE}/generated_forcefield/10Q5_CROSSPARGEN_VP_DEDUP.ff"
FIRST_DRY="${SYSTEM_DIR}/first_dry_relaxation_11ns"
PRIMARY="${SYSTEM_DIR}/selector_seed_1009179"
REPLAY="${SYSTEM_DIR}/selector_seed_1009179_replay"
REACTION="${SYSTEM_DIR}/reaction_seed_1009179"
PRECLEAN="${SYSTEM_DIR}/pre_cleanup_qc"
CLEANUP="${SYSTEM_DIR}/cleanup"

IFS=',' read -r -a ELIGIBLE_INDICES <<<"${ELIGIBLE_CSV}"
ELIGIBLE_ARGS=()
for index in "${ELIGIBLE_INDICES[@]}"; do
    ELIGIBLE_ARGS+=(--eligible-cu-index "${index}")
done

cd "${PROJECT_DIR}"

"${PY}" scripts/run_first_dry_qc.py \
    --run-dir "${FIRST_DRY}" --forcefield "${ORDINARY_FF}" \
    --chain-count 10 --jobs 32

for output in "${PRIMARY}" "${REPLAY}"; do
    "${PY}" scripts/run_v5_selector.py \
        --gro "${FIRST_DRY}/annealing.gro" --v5 "${V5}" --out "${output}" \
        --chain-count 10 --residues-per-chain 150 \
        --precursor-residue N01 --product-residue B01 --attachment-atom N2 \
        --cu-count-per-cru 10 "${ELIGIBLE_ARGS[@]}" \
        --crosslinks 120 --seed 1009179
done

"${PY}" scripts/audit_selector_replay.py \
    --primary "${PRIMARY}" --replay "${REPLAY}" \
    --output "${SYSTEM_DIR}/selector_determinism_audit.json"

"${PY}" scripts/run_reaction_application.py \
    --system "${SYSTEM}" --gro "${FIRST_DRY}/annealing.gro" \
    --selected-pairs "${PRIMARY}/selected_pairs.csv" \
    --source-package "${SOURCE_PACKAGE}" --forcefield "${PRODUCTION_FF}" \
    --out "${REACTION}" --chain-count 10 --residues-per-chain 150 \
    --precursor-residue N01 --product-residue B01 --attachment-atom N2 \
    --crosslinker-template-state XLINK --crosslinker-residue XLK \
    --crosslinks 120

"${PY}" scripts/run_crosslink_topology_gate.py \
    --system "${SYSTEM}" --package "${PRODUCTION_PACKAGE}" \
    --reaction-audit "${REACTION}/reaction_application_audit.json" --gmx "${GMX}"

"${PY}" scripts/run_pre_cleanup_qc.py \
    --topology-gate-audit "${PRODUCTION_PACKAGE}/generalized_topology_gate_audit.json" \
    --output-dir "${PRECLEAN}" --jobs 32

"${PY}" scripts/run_make_dry_style_cleanup.py prepare \
    --workdir "${CLEANUP}" --source-gro "${PRECLEAN}/conf.gro" \
    --source-top "${PRECLEAN}/topol.top" --system "${SYSTEM}" \
    --lammps-ranks 8 --run-steps 200000 --jobs 32

"${PY}" scripts/run_make_dry_style_cleanup.py lammps \
    --workdir "${CLEANUP}" --system "${SYSTEM}" \
    --lammps-ranks 8 --run-steps 200000 --jobs 32
