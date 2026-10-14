#!/usr/bin/env bash

# Shared lifecycle helpers for evidence-scoped force-field workers. Source this file
# after defining WORK_ROOT and a stable worker name.

benchmark_write_status() {
  local state="$1"
  local message="$2"
  local temporary="${BENCHMARK_STATUS_PATH}.tmp.$$"
  {
    printf 'state=%s\n' "${state}"
    printf 'pid=%s\n' "$$"
    printf 'updated_at=%s\n' "$(date --iso-8601=seconds)"
    printf 'message=%s\n' "${message}"
  } >"${temporary}"
  mv -f "${temporary}" "${BENCHMARK_STATUS_PATH}"
}

benchmark_worker_exit() {
  local exit_code=$?
  if (( exit_code != 0 )); then
    benchmark_write_status "failed_or_interrupted" "worker exited with code ${exit_code}"
  fi
}

benchmark_prepare_worker() {
  local work_root="$1"
  local worker_name="$2"

  mkdir -p "${work_root}"
  command -v flock >/dev/null 2>&1 || {
    echo "ERROR: flock is required but was not found." >&2
    return 2
  }

  exec 9>"${work_root}/.${worker_name}.lock"
  if ! flock -n 9; then
    echo "ERROR: ${worker_name} is already active in ${work_root}." >&2
    return 3
  fi

  BENCHMARK_STATUS_PATH="${work_root}/${worker_name}.status"
  export BENCHMARK_STATUS_PATH
  trap benchmark_worker_exit EXIT
  trap 'exit 130' INT
  trap 'exit 143' TERM
  benchmark_write_status "running" "worker acquired its exclusive output lock"
}

benchmark_require_file() {
  local path="$1"
  local description="$2"
  [[ -r "${path}" ]] || {
    echo "ERROR: ${description} is not readable: ${path}" >&2
    return 4
  }
}

benchmark_require_executable() {
  local path="$1"
  local description="$2"
  [[ -x "${path}" ]] || {
    echo "ERROR: ${description} is not executable: ${path}" >&2
    return 5
  }
}

benchmark_require_directory() {
  local path="$1"
  local description="$2"
  [[ -d "${path}" ]] || {
    echo "ERROR: ${description} directory does not exist: ${path}" >&2
    return 6
  }
}

benchmark_complete_worker() {
  local message="$1"
  benchmark_write_status "completed" "${message}"
  trap - EXIT INT TERM
}
