#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${T1_SERIAL_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/T1_REMAINING_SERIAL}"
STATUS_PATH="${WORK_ROOT}/t1_remaining_serial.status"
SUMMARY_PATH="${WORK_ROOT}/t1_remaining_serial.tsv"
T1_A10_RUNNER="${T1_A10_RUNNER:-${SCRIPT_DIR}/run_a10_pva_hdi_forcefield_and_dry2d.sh}"
T1_A32_RUNNER="${T1_A32_RUNNER:-${SCRIPT_DIR}/run_a32_pbi_pdbx_m_state_forcefield_and_dry2d.sh}"
T1_A31_RUNNER="${T1_A31_RUNNER:-${SCRIPT_DIR}/run_a31_pei_egde_forcefield_and_dry2d.sh}"
T1_A44_RUNNER="${T1_A44_RUNNER:-${SCRIPT_DIR}/run_a44_f3_pbd_ipdi_forcefield_and_dry2d.sh}"
CURRENT_CASE="preflight"

mkdir -p "${WORK_ROOT}"
command -v flock >/dev/null 2>&1 || {
  echo "ERROR: flock is required but was not found." >&2
  exit 2
}
exec 9>"${WORK_ROOT}/.t1_remaining_serial.lock"
flock -n 9 || {
  echo "ERROR: another T1 remaining-cases serial pipeline is active." >&2
  exit 3
}

write_status() {
  local state="$1"
  local message="$2"
  local temporary="${STATUS_PATH}.tmp.$$"
  {
    printf 'state=%s\n' "${state}"
    printf 'current_case=%s\n' "${CURRENT_CASE}"
    printf 'pid=%s\n' "$$"
    printf 'updated_at=%s\n' "$(date --iso-8601=seconds)"
    printf 'message=%s\n' "${message}"
  } > "${temporary}"
  mv -f "${temporary}" "${STATUS_PATH}"
}

on_exit() {
  local exit_code=$?
  if (( exit_code != 0 )); then
    write_status failed_or_interrupted \
      "serial pipeline stopped in ${CURRENT_CASE} with code ${exit_code}"
  fi
}
trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

for runner in \
  "${T1_A10_RUNNER}" \
  "${T1_A32_RUNNER}" \
  "${T1_A31_RUNNER}" \
  "${T1_A44_RUNNER}"; do
  [[ -r "${runner}" ]] || {
    echo "ERROR: T1 case runner is not readable: ${runner}" >&2
    exit 4
  }
done

printf 'case\tstarted_at\tcompleted_at\tstate\trunner\n' > "${SUMMARY_PATH}"

run_case() {
  local case_id="$1"
  local runner="$2"
  local started_at
  local completed_at
  CURRENT_CASE="${case_id}"
  started_at="$(date --iso-8601=seconds)"
  write_status running "${case_id}: force-field package then 10 nm dry2d"
  printf '[%s] starting %s via %s\n' "${started_at}" "${case_id}" "${runner}"
  bash "${runner}"
  completed_at="$(date --iso-8601=seconds)"
  printf '%s\t%s\t%s\tcompleted\t%s\n' \
    "${case_id}" "${started_at}" "${completed_at}" "${runner}" \
    >> "${SUMMARY_PATH}"
  printf '[%s] completed %s\n' "${completed_at}" "${case_id}"
}

# Fixed order keeps only one RESP/dry2d workload active at a time. Re-running
# this script validates and reuses immutable packages and resumes existing runs.
run_case A10 "${T1_A10_RUNNER}"
run_case A32 "${T1_A32_RUNNER}"
run_case A31 "${T1_A31_RUNNER}"
run_case A44_F3 "${T1_A44_RUNNER}"

CURRENT_CASE="none"
write_status completed "A10, A32, A31, and A44-F3 completed serially"
trap - EXIT INT TERM
printf 'All remaining T1 force-field and 10 nm dry2d pipelines completed.\n'
