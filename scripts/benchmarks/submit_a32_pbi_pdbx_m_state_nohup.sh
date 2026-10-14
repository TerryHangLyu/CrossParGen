#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A32_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A32_PBI_PDBX_M_STATE}"
LOG_PATH="${WORK_ROOT}/a32_forcefield_and_dry2d.nohup.log"
PID_PATH="${WORK_ROOT}/a32_forcefield_and_dry2d.pid"

mkdir -p "${WORK_ROOT}"
exec 9>"${WORK_ROOT}/.a32_forcefield_and_dry2d_submit.lock"
flock -n 9 || {
  echo "ERROR: another A32 submission is in progress." >&2
  exit 2
}
if [[ -f "${PID_PATH}" ]]; then
  old_pid="$(cat "${PID_PATH}")"
  if [[ "${old_pid}" =~ ^[0-9]+$ ]] && kill -0 "${old_pid}" 2>/dev/null; then
    echo "ERROR: A32 force-field/dry2d pipeline is already running with PID ${old_pid}." >&2
    exit 3
  fi
fi
printf '\n[%s] submitting A32 force-field and dry2d pipeline\n' \
  "$(date --iso-8601=seconds)" >>"${LOG_PATH}"
nohup bash "${SCRIPT_DIR}/run_a32_pbi_pdbx_m_state_forcefield_and_dry2d.sh" \
  >>"${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" >"${PID_PATH}"
printf 'submitted pid=%s log=%s\n' "${pid}" "${LOG_PATH}"
