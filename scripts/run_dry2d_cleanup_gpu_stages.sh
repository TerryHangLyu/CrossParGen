#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 SYSTEM RUN_ROOT" >&2
    exit 2
fi

SYSTEM=$1
RUN_ROOT=$(realpath "$2")
PROJECT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORK_ROOT=$(cd "${PROJECT_DIR}/.." && pwd)
PY="${WORK_ROOT}/.conda_xpoly/bin/python"
GMX="/shared/easybuild/software/GROMACS/2024.4-foss-2023b-CUDA-12.4.0/bin/gmx"
SYSTEM_DIR="${RUN_ROOT}/system${SYSTEM}"
CLEANUP="${SYSTEM_DIR}/cleanup"

cd "${PROJECT_DIR}"

# The first ordinary EM is diagnostic input to the repair loop. It may return
# nonzero when repairable bonds or piercings remain, but it must produce opt.gro.
set +e
"${PY}" scripts/run_make_dry_style_cleanup.py gromacs \
    --workdir "${CLEANUP}" --system "${SYSTEM}" --gmx "${GMX}" \
    --ntomp 8 --gpu-id 0 --jobs 32
FIRST_EM_RC=$?
set -e
if [[ ! -s "${CLEANUP}/opt.gro" ]]; then
    echo "First GROMACS EM failed to produce opt.gro (rc=${FIRST_EM_RC})" >&2
    exit 1
fi

"${PY}" scripts/run_make_dry_style_cleanup.py repair \
    --workdir "${CLEANUP}" --system "${SYSTEM}" --gmx "${GMX}" \
    --ntomp 8 --gpu-id 0 --jobs 32 --repair-attempts 3

"${PY}" scripts/run_make_dry_style_cleanup.py restore-box \
    --workdir "${CLEANUP}" --system "${SYSTEM}" --jobs 32

"${PY}" scripts/run_make_dry_style_cleanup.py final-2d \
    --workdir "${CLEANUP}" --system "${SYSTEM}" --gmx "${GMX}" \
    --ntomp 8 --gpu-id 0 --jobs 32

"${PY}" scripts/run_make_dry_style_cleanup.py connectivity \
    --workdir "${CLEANUP}" --system "${SYSTEM}" --jobs 32 \
    --excluded-resname CL --crosslinker-resname XLK

"${PY}" scripts/write_dry2d_cleanup_report.py \
    --system-dir "${SYSTEM_DIR}" --system "${SYSTEM}"
"${PY}" scripts/materialize_dry2d_goal_outputs.py --system-dir "${SYSTEM_DIR}"
