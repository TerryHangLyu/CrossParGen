#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A32_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A32_PBI_PDBX_M_STATE}"
LOG_PATH="${WORK_ROOT}/a32_m_state_forcefield.log"
PID_PATH="${WORK_ROOT}/a32_m_state_forcefield.pid"

mkdir -p "${WORK_ROOT}"
nohup bash "${SCRIPT_DIR}/run_a32_pbi_pdbx_m_state_forcefield.sh" \
  >"${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" >"${PID_PATH}"
printf 'submitted pid=%s log=%s\n' "${pid}" "${LOG_PATH}"
