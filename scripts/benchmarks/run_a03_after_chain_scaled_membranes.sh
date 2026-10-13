#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
MEMBRANE_ROOT="${A03_MEMBRANE_ROOT:-${REPO_ROOT}/../../Sensitivity_Analysis_of_Thickness/chain_scaled_6_to_24}"
WORK_ROOT="${A03_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A03_P4VP_DBB}"
STATUS_PATH="${WORK_ROOT}/a03_after_membrane.status"
WAIT_SECONDS="${A03_WAIT_SECONDS:-60}"
A03_RUNNER="${A03_RUNNER:-${SCRIPT_DIR}/run_a03_p4vp_dibromobutane_forcefield.sh}"
A03_DRY2D_RUNNER="${A03_DRY2D_RUNNER:-${SCRIPT_DIR}/run_a03_p4vp_dibromobutane_dry2d.sh}"

CASES=(
  6.0nm_C6_XL72
  9.0nm_C9_XL108
  12.0nm_C12_XL144
  15.0nm_C15_XL180
  18.0nm_C18_XL216
  21.0nm_C21_XL252
  24.0nm_C24_XL288
)

mkdir -p "${WORK_ROOT}"

command -v flock >/dev/null 2>&1 || {
  echo "ERROR: flock is required but was not found." >&2
  exit 2
}

exec 9>"${WORK_ROOT}/.a03_after_membrane.lock"
if ! flock -n 9; then
  echo "ERROR: another deferred A03 task is already active." >&2
  exit 3
fi

write_status() {
  local state="$1"
  local message="$2"
  local tmp="${STATUS_PATH}.tmp.$$"
  {
    printf 'state=%s\n' "${state}"
    printf 'pid=%s\n' "$$"
    printf 'updated_at=%s\n' "$(date --iso-8601=seconds)"
    printf 'message=%s\n' "${message}"
  } >"${tmp}"
  mv -f "${tmp}" "${STATUS_PATH}"
}

on_exit() {
  local exit_code=$?
  if (( exit_code != 0 )); then
    write_status "failed_or_interrupted" "deferred workflow exited with code ${exit_code}"
  fi
}

trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

[[ -d "${MEMBRANE_ROOT}" ]] || {
  echo "ERROR: membrane batch directory not found: ${MEMBRANE_ROOT}" >&2
  exit 4
}
[[ -x "${A03_RUNNER}" || -f "${A03_RUNNER}" ]] || {
  echo "ERROR: A03 runner not found: ${A03_RUNNER}" >&2
  exit 5
}
[[ -x "${A03_DRY2D_RUNNER}" || -f "${A03_DRY2D_RUNNER}" ]] || {
  echo "ERROR: A03 dry2d runner not found: ${A03_DRY2D_RUNNER}" >&2
  exit 5
}
[[ "${WAIT_SECONDS}" =~ ^[1-9][0-9]*$ ]] || {
  echo "ERROR: A03_WAIT_SECONDS must be a positive integer." >&2
  exit 6
}

echo "[$(date --iso-8601=seconds)] Waiting for the chain-scaled membrane batch."
echo "membrane_root=${MEMBRANE_ROOT}"
echo "a03_runner=${A03_RUNNER}"
echo "a03_dry2d_runner=${A03_DRY2D_RUNNER}"
write_status "waiting_for_membranes" "waiting for all seven completed markers"

while true; do
  pending=()
  for case_name in "${CASES[@]}"; do
    case_dir="${MEMBRANE_ROOT}/${case_name}"
    if [[ -f "${case_dir}/completed.txt" ]]; then
      continue
    fi
    if [[ -f "${case_dir}/failed.txt" ]]; then
      echo "ERROR: membrane case failed before completion: ${case_name}" >&2
      echo "failure_marker=${case_dir}/failed.txt" >&2
      exit 7
    fi
    pending+=("${case_name}")
  done

  batch_state="missing"
  if [[ -f "${MEMBRANE_ROOT}/batch_status.txt" ]]; then
    batch_state="$(sed -n 's/^state=//p' "${MEMBRANE_ROOT}/batch_status.txt" | tail -1)"
  fi

  if (( ${#pending[@]} == 0 )) && [[ "${batch_state}" == "completed" ]]; then
    break
  fi
  if [[ "${batch_state}" == "failed_or_interrupted" ]]; then
    echo "ERROR: membrane batch ended before all seven cases completed." >&2
    exit 8
  fi

  pending_text="${pending[*]:-none; waiting for batch completion status}"
  echo "[$(date --iso-8601=seconds)] waiting: batch_state=${batch_state} pending=${pending_text}"
  write_status "waiting_for_membranes" "batch_state=${batch_state}; pending=${pending_text}"
  sleep "${WAIT_SECONDS}"
done

echo "[$(date --iso-8601=seconds)] All membrane cases completed; starting A03."
write_status "running_a03_forcefield" "all membrane completion markers and batch completion status verified"
bash "${A03_RUNNER}"

echo "[$(date --iso-8601=seconds)] A03 force-field package completed; starting 10 nm dry2d."
write_status "running_a03_dry2d" "A03 force-field package completed successfully"
bash "${A03_DRY2D_RUNNER}"

write_status "completed" "A03 force-field package and 10 nm dry2d workflows completed"
trap - EXIT
echo "[$(date --iso-8601=seconds)] A03 force-field and dry2d workflows completed."
