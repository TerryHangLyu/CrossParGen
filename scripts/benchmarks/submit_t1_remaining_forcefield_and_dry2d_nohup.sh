#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${T1_SERIAL_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/T1_REMAINING_SERIAL}"
LOG_PATH="${WORK_ROOT}/t1_remaining_serial.nohup.log"
PID_PATH="${WORK_ROOT}/t1_remaining_serial.pid"

mkdir -p "${WORK_ROOT}"
exec 9>"${WORK_ROOT}/.t1_remaining_submit.lock"
flock -n 9 || {
  echo "ERROR: another T1 serial submission is in progress." >&2
  exit 2
}
if [[ -f "${PID_PATH}" ]]; then
  old_pid="$(cat "${PID_PATH}")"
  if [[ "${old_pid}" =~ ^[0-9]+$ ]] && kill -0 "${old_pid}" 2>/dev/null; then
    echo "ERROR: T1 serial pipeline is already running with PID ${old_pid}." >&2
    exit 3
  fi
fi

printf '\n[%s] submitting remaining T1 force-field and dry2d pipelines\n' \
  "$(date --iso-8601=seconds)" >> "${LOG_PATH}"
nohup bash "${SCRIPT_DIR}/run_t1_remaining_forcefield_and_dry2d_serial.sh" \
  >> "${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" > "${PID_PATH}"
printf 'submitted pid=%s log=%s\n' "${pid}" "${LOG_PATH}"
