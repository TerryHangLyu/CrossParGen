#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A44_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE}"
STATUS_PATH="${WORK_ROOT}/a44_f3_forcefield_and_dry2d.status"
A44_FORCEFIELD_RUNNER="${A44_FORCEFIELD_RUNNER:-${SCRIPT_DIR}/run_a44_f3_pbd_ipdi_forcefield.sh}"
A44_DRY2D_RUNNER="${A44_DRY2D_RUNNER:-${SCRIPT_DIR}/run_a44_f3_pbd_ipdi_dry2d.sh}"

mkdir -p "${WORK_ROOT}"
command -v flock >/dev/null 2>&1 || {
  echo "ERROR: flock is required but was not found." >&2
  exit 2
}
exec 9>"${WORK_ROOT}/.a44_f3_forcefield_and_dry2d.lock"
flock -n 9 || {
  echo "ERROR: another A44-F3 force-field/dry2d pipeline is active." >&2
  exit 3
}

write_status() {
  local state="$1"
  local message="$2"
  local temporary="${STATUS_PATH}.tmp.$$"
  {
    printf 'state=%s\n' "${state}"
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
      "A44-F3 force-field/dry2d pipeline exited with code ${exit_code}"
  fi
}
trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

write_status running_forcefield "building or validating the immutable A44-F3 package"
bash "${A44_FORCEFIELD_RUNNER}"

write_status running_dry2d "force-field package validated; starting 10 nm dry2d"
bash "${A44_DRY2D_RUNNER}"

write_status completed "A44-F3 force-field package and 10 nm dry2d completed"
trap - EXIT INT TERM
printf 'A44-F3 force-field and 10 nm dry2d pipeline completed.\n'
