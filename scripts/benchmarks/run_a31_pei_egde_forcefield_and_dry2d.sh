#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
WORK_ROOT="${A31_WORK_ROOT:-${REPO_ROOT}/../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB}"
STATUS_PATH="${WORK_ROOT}/a31_forcefield_and_dry2d.status"
A31_FORCEFIELD_RUNNER="${A31_FORCEFIELD_RUNNER:-${SCRIPT_DIR}/run_a31_pei_egde_forcefield.sh}"
A31_DRY2D_RUNNER="${A31_DRY2D_RUNNER:-${SCRIPT_DIR}/run_a31_pei_egde_dry2d.sh}"

mkdir -p "${WORK_ROOT}"
command -v flock >/dev/null 2>&1 || {
  echo "ERROR: flock is required but was not found." >&2
  exit 2
}
exec 9>"${WORK_ROOT}/.a31_forcefield_and_dry2d.lock"
flock -n 9 || {
  echo "ERROR: another A31 force-field/dry2d pipeline is active." >&2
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
      "A31 force-field/dry2d pipeline exited with code ${exit_code}"
  fi
}
trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

write_status running_forcefield "building or validating the immutable A31 package"
bash "${A31_FORCEFIELD_RUNNER}"

write_status running_dry2d "force-field package validated; starting 10 nm dry2d"
bash "${A31_DRY2D_RUNNER}"

write_status completed "A31 force-field package and 10 nm dry2d completed"
trap - EXIT INT TERM
printf 'A31 force-field and 10 nm dry2d pipeline completed.\n'
