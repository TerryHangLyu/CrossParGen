#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
data_root="$(dirname "${repo_root}")"
run_root="${data_root}/pyridine_bulk3d_6chains_dp150_series"

# Preserve the initial chain number density of the accepted 20-chain bulk3d
# builds (30.65368 nm cube), not the legacy box metadata in the input packages.
box_nm=20.520583
systems=(091 181 271 361)
crosslink_counts=(48 60 72 84)

mkdir -p "${run_root}"

for system in "${systems[@]}"; do
  package="${data_root}/system${system}_crosspargen_dry2d_transfer_20260924/PYRIDINE_${system}_LIGPARGEN_RESP.cpgpkg"
  if [[ ! -f "${package}" ]]; then
    printf 'Missing chemistry package: %s\n' "${package}" >&2
    exit 2
  fi
  python -m crosspargen.cli package-validate --chemistry-package "${package}"
  python - "${package}" "${system}" <<'PY'
import json
import sys
from zipfile import ZipFile

with ZipFile(sys.argv[1]) as archive:
    manifest = json.loads(archive.read("manifest.json"))
expected = f"PYRIDINE_{sys.argv[2]}_LIGPARGEN_RESP"
if manifest.get("system_name") != expected:
    raise SystemExit(f"Expected {expected}, got {manifest.get('system_name')!r}")
PY
done

for system in "${systems[@]}"; do
  package="${data_root}/system${system}_crosspargen_dry2d_transfer_20260924/PYRIDINE_${system}_LIGPARGEN_RESP.cpgpkg"
  for crosslinks in "${crosslink_counts[@]}"; do
    run_dir="${run_root}/${system}/xlinks_${crosslinks}"
    mkdir -p "${run_dir}"
    printf '[%s] starting system=%s chains=6 DP=150 crosslinks=%s run_dir=%s\n' \
      "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${system}" "${crosslinks}" "${run_dir}" \
      | tee -a "${run_dir}/build.log"
    python -m crosspargen.cli bulk3d-build \
      --chemistry-package "${package}" \
      --run-dir "${run_dir}" \
      --system-label "PYRIDINE_${system}_BULK3D_C6_DP150_XL${crosslinks}" \
      --chains 6 \
      --cus-per-chain 150 \
      --crosslinks "${crosslinks}" \
      --box-height-nm "${box_nm}" \
      --box-nm "${box_nm}" "${box_nm}" "${box_nm}" \
      --candidate-index 0 \
      --candidate-count 1 \
      --min-successful-candidates 1 \
      --gromacs-ntomp 8 \
      --lammps-cpu-ranks 8 \
      --lammps-acceleration cpu \
      --execute-topology \
      --execute-cleanup \
      --execute-formal-annealing \
      2>&1 | tee -a "${run_dir}/build.log"
    printf '[%s] completed system=%s crosslinks=%s\n' \
      "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${system}" "${crosslinks}" \
      | tee -a "${run_dir}/build.log"
  done
done
