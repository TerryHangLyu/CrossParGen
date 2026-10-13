#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A03_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A03_P4VP_DBB}"
LOG_PATH="${WORK_ROOT}/a03_after_membrane.log"
PID_PATH="${WORK_ROOT}/a03_after_membrane.pid"

mkdir -p "${WORK_ROOT}"

if [[ -f "${PID_PATH}" ]]; then
  old_pid="$(cat "${PID_PATH}")"
  if [[ "${old_pid}" =~ ^[0-9]+$ ]] && kill -0 "${old_pid}" 2>/dev/null; then
    echo "ERROR: deferred A03 task is already running with PID ${old_pid}." >&2
    exit 2
  fi
fi

nohup bash "${SCRIPT_DIR}/run_a03_after_chain_scaled_membranes.sh" \
  >"${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" >"${PID_PATH}"
printf 'submitted pid=%s log=%s\n' "${pid}" "${LOG_PATH}"
