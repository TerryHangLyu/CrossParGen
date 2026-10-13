#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A03_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A03_P4VP_DBB}"
LOG_PATH="${WORK_ROOT}/a03_forcefield.log"
PID_PATH="${WORK_ROOT}/a03_forcefield.pid"

mkdir -p "${WORK_ROOT}"
nohup bash "${SCRIPT_DIR}/run_a03_p4vp_dibromobutane_forcefield.sh" \
  >"${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" >"${PID_PATH}"
printf 'submitted pid=%s log=%s\n' "${pid}" "${LOG_PATH}"
