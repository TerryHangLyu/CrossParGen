#!/usr/bin/env bash
set -euo pipefail

# Local sequential worker intended to be launched once with nohup. Keeping the
# seven systems in one process prevents them from competing for one GPU.

REPO_ROOT="/scratch/shared/terry/work/membrane_project/membrane_simulation/Crosslink_everything/CrossParGen_to_github_0"
OUTPUT_ROOT="/scratch/shared/terry/work/membrane_project/membrane_simulation/Sensitivity_Analysis_of_Thickness/chain_scaled_6_to_24"
CHEMISTRY_PACKAGE="/scratch/shared/terry/work/membrane_project/membrane_simulation/Sensitivity_Analysis_of_Thickness/10.0nm/PYRIDINE_181_LIGPARGEN_RESP.cpgpkg"
EXPECTED_PACKAGE_SHA256="8f4a227762302b0d2be96cb0e0c92569debeaf5608944dc5e66c1d7b0525eb49"
CONDA_ROOT="/home/terry/Desktop/Software/miniconda3"
CONDA_ENV="xpoly-gpu"

mkdir -p "$OUTPUT_ROOT"

LOCK_FILE="$OUTPUT_ROOT/.chain_scaled_dry2d.lock"
STATUS_FILE="$OUTPUT_ROOT/batch_status.txt"
PID_FILE="$OUTPUT_ROOT/batch.pid"

command -v flock >/dev/null 2>&1 || {
    echo "ERROR: flock is required but was not found." >&2
    exit 2
}

exec 9>"$LOCK_FILE"
if ! flock -n 9; then
    echo "ERROR: another chain-scaled dry2d batch already holds $LOCK_FILE" >&2
    exit 3
fi

write_status() {
    local state="$1"
    local exit_code="$2"
    local tmp="${STATUS_FILE}.tmp.$$"
    {
        printf 'state=%s\n' "$state"
        printf 'pid=%s\n' "$$"
        printf 'exit_code=%s\n' "$exit_code"
        printf 'updated_at=%s\n' "$(date --iso-8601=seconds)"
    } >"$tmp"
    mv -f "$tmp" "$STATUS_FILE"
}

on_exit() {
    local exit_code=$?
    if (( exit_code == 0 )); then
        write_status "completed" "$exit_code"
    else
        write_status "failed_or_interrupted" "$exit_code"
    fi
}

trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

printf '%s\n' "$$" >"$PID_FILE"
write_status "running" 0

if [[ ! -f "$CHEMISTRY_PACKAGE" ]]; then
    echo "ERROR: chemistry package not found: $CHEMISTRY_PACKAGE" >&2
    exit 4
fi

actual_package_sha256="$(sha256sum "$CHEMISTRY_PACKAGE" | awk '{print $1}')"
if [[ "$actual_package_sha256" != "$EXPECTED_PACKAGE_SHA256" ]]; then
    echo "ERROR: chemistry package SHA256 mismatch" >&2
    echo "expected: $EXPECTED_PACKAGE_SHA256" >&2
    echo "actual:   $actual_package_sha256" >&2
    exit 5
fi

if [[ ! -f "$CONDA_ROOT/etc/profile.d/conda.sh" ]]; then
    echo "ERROR: Conda initialization script not found under $CONDA_ROOT" >&2
    exit 6
fi

# shellcheck source=/dev/null
source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
hash -r

command -v crosspargen >/dev/null 2>&1 || {
    echo "ERROR: crosspargen is unavailable after activating $CONDA_ENV" >&2
    exit 7
}

export PYTHONUNBUFFERED=1

{
    printf 'started_at=%s\n' "$(date --iso-8601=seconds)"
    printf 'repository=%s\n' "$REPO_ROOT"
    printf 'git_commit=%s\n' "$(git -C "$REPO_ROOT" rev-parse HEAD)"
    printf 'chemistry_package=%s\n' "$CHEMISTRY_PACKAGE"
    printf 'chemistry_package_sha256=%s\n' "$actual_package_sha256"
    printf 'conda_environment=%s\n' "$CONDA_DEFAULT_ENV"
    printf 'python=%s\n' "$(command -v python)"
    printf 'crosspargen=%s\n' "$(command -v crosspargen)"
    printf 'cuda_visible_devices=%s\n' "${CUDA_VISIBLE_DEVICES:-unset}"
} >"$OUTPUT_ROOT/batch_provenance.txt"

echo "[$(date --iso-8601=seconds)] Validating chemistry package"
crosspargen package-validate \
    --chemistry-package "$CHEMISTRY_PACKAGE" \
    2>&1 | tee "$OUTPUT_ROOT/package_validate.log"

run_one() {
    local height_nm="$1"
    local chains="$2"
    local crosslinks="$3"
    local height_tag="${height_nm//./p}"
    local case_name="${height_nm}nm_C${chains}_XL${crosslinks}"
    local case_dir="$OUTPUT_ROOT/$case_name"
    local case_log="$case_dir/crosspargen.console.log"
    local label="PYRIDINE_181_DRY2D_C${chains}_XL${crosslinks}_H${height_tag}NM"
    local command_rc

    mkdir -p "$case_dir"
    {
        echo
        echo "===== attempt started $(date --iso-8601=seconds) ====="
        printf 'case=%s chains=%s crosslinks=%s box_height_nm=%s\n' \
            "$case_name" "$chains" "$crosslinks" "$height_nm"
    } | tee -a "$case_log"

    if (
        cd "$case_dir"
        crosspargen dry2d-build \
            --chemistry-package "$CHEMISTRY_PACKAGE" \
            --run-dir ./run \
            --system-label "$label" \
            --chains "$chains" \
            --cus-per-chain 150 \
            --crosslinks "$crosslinks" \
            --box-height-nm "$height_nm" \
            --candidate-index 0 \
            --candidate-count 1 \
            --min-successful-candidates 1 \
            --uniformity-report-only \
            --gromacs-ntomp 8 \
            --lammps-cpu-ranks 8 \
            --lammps-gpu-ranks 1 \
            --lammps-kokkos-threads 1 \
            --lammps-acceleration cpu \
            --annealing-pressure-bar 100 \
            --execute-topology \
            --execute-cleanup \
            --execute-formal-annealing \
            --anneal-until-energy-saturated \
            --annealing-min-cycles 3 \
            --annealing-max-cycles 10 \
            --annealing-patience 2
    ) 2>&1 | tee -a "$case_log"; then
        printf 'completed_at=%s\n' "$(date --iso-8601=seconds)" \
            >"$case_dir/completed.txt"
        echo "[$(date --iso-8601=seconds)] PASS: $case_name" | tee -a "$case_log"
    else
        command_rc=${PIPESTATUS[0]}
        {
            printf 'failed_at=%s\n' "$(date --iso-8601=seconds)"
            printf 'exit_code=%s\n' "$command_rc"
        } >"$case_dir/failed.txt"
        echo "[$(date --iso-8601=seconds)] FAIL: $case_name (exit $command_rc)" \
            | tee -a "$case_log" >&2
        return "$command_rc"
    fi
}

# height_nm, chains, crosslinks. The crosslinker count remains 12 per chain.
run_one 6.0  6  72
run_one 9.0  9  108
run_one 12.0 12 144
run_one 15.0 15 180
run_one 18.0 18 216
run_one 21.0 21 252
run_one 24.0 24 288

echo "[$(date --iso-8601=seconds)] All seven dry2d systems completed."
