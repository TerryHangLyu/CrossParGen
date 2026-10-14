#!/usr/bin/env bash
set -euo pipefail

BENCHMARK_ID="${1:-}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
T2_ROOT="${CROSSPARGEN_T2_ROOT:-${REPO_ROOT}/../xpoly_tier2_forcefield_packages}"

case "${BENCHMARK_ID}" in
  A01)
    KEY=a01
    WORK_ROOT="${A01_WORK_ROOT:-${T2_ROOT}/A01_PS_PDCMB_PARA}"
    ;;
  A13)
    KEY=a13
    WORK_ROOT="${A13_WORK_ROOT:-${T2_ROOT}/A13_NEUTRAL_PAA_BDDE}"
    ;;
  A19)
    KEY=a19
    WORK_ROOT="${A19_WORK_ROOT:-${T2_ROOT}/A19_CELLULOSE_BDDE_C6}"
    ;;
  B16)
    KEY=b16
    WORK_ROOT="${B16_WORK_ROOT:-${T2_ROOT}/B16_SBR_S3_FIGURE_ADDITION}"
    ;;
  *)
    echo "Usage: $0 {A01|A13|A19|B16}" >&2
    exit 2
    ;;
esac

LOG_PATH="${WORK_ROOT}/${KEY}_forcefield_and_dry2d.nohup.log"
PID_PATH="${WORK_ROOT}/${KEY}_forcefield_and_dry2d.pid"

mkdir -p "${WORK_ROOT}"
exec 9>"${WORK_ROOT}/.${KEY}_submit.lock"
flock -n 9 || {
  echo "ERROR: another ${BENCHMARK_ID} submission is in progress." >&2
  exit 3
}
if [[ -f "${PID_PATH}" ]]; then
  old_pid="$(cat "${PID_PATH}")"
  if [[ "${old_pid}" =~ ^[0-9]+$ ]] && kill -0 "${old_pid}" 2>/dev/null; then
    echo "ERROR: ${BENCHMARK_ID} is already running with PID ${old_pid}." >&2
    exit 4
  fi
fi

printf '\n[%s] submitting %s force-field and dry2d pipeline\n' \
  "$(date --iso-8601=seconds)" "${BENCHMARK_ID}" >> "${LOG_PATH}"
nohup bash "${SCRIPT_DIR}/run_t2_primary_source_forcefield_and_dry2d.sh" \
  "${BENCHMARK_ID}" >> "${LOG_PATH}" 2>&1 &
pid=$!
printf '%s\n' "${pid}" > "${PID_PATH}"
printf 'submitted benchmark=%s pid=%s log=%s\n' \
  "${BENCHMARK_ID}" "${pid}" "${LOG_PATH}"
