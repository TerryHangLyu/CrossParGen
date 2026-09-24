#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bossdir="${BOSSdir:?Set BOSSdir to the local BOSS 5.1 installation}"
python_exe="${PYTHON_EXE:-python}"
ligpargen="${LIGPARGEN_EXE:-$(command -v ligpargen || true)}"
run_root="${EXPERIMENT_RUN_ROOT:-$script_dir/reproduction_$(date +%Y%m%d_%H%M%S)}"

for executable in "$bossdir/BOSS" "$bossdir/autozmat" "$bossdir/miscexec/typeQLJ" "$ligpargen"; do
  if [[ ! -x "$executable" ]]; then
    echo "Required executable is missing: $executable" >&2
    exit 66
  fi
done

mkdir -p "$run_root"
"$python_exe" "$script_dir/generate_test_molecules.py" --out-dir "$run_root"

BOSS_NB_CUTOFF=12.0000 BOSSdir="$bossdir" \
  "$script_dir/run_direct_boss.sh" \
  "$run_root/n_decane_control/n_decane_control.mol" \
  "$run_root/n_decane_control/direct_boss"

BOSS_NB_CUTOFF=12.0000 BOSSdir="$bossdir" \
  "$script_dir/run_direct_boss.sh" \
  "$run_root/n_octacontane_gt200/n_octacontane_gt200.mol" \
  "$run_root/n_octacontane_gt200/direct_boss"

mkdir -p "$run_root/n_decane_control/ligpargen_control"
BOSSdir="$bossdir" "$ligpargen" \
  -i "$run_root/n_decane_control/n_decane_control.mol" \
  -n n_decane_control \
  -p "$run_root/n_decane_control/ligpargen_control" \
  -r DEC \
  -c 0 \
  -o 0 \
  -cgen CM1A \
  -debug

"$python_exe" "$script_dir/audit_direct_boss.py" \
  --target-run "$run_root/n_octacontane_gt200/direct_boss" \
  --control-run "$run_root/n_decane_control/direct_boss" \
  --ligpargen-control-out "$run_root/n_decane_control/ligpargen_control/out" \
  --ligpargen-control-itp "$run_root/n_decane_control/ligpargen_control/n_decane_control.gmx.itp" \
  --output "$run_root/direct_boss_parameter_audit.json"

echo "Direct-BOSS experiment completed: $run_root"
