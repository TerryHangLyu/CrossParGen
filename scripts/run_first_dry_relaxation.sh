#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 RUN_DIR CHAIN_PDB BOX_GRO FORCEFIELD_DIR CHAIN_COUNT" >&2
    exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd "${SCRIPT_DIR}/.." && pwd)
RUN_DIR=$(realpath -m "$1")
CHAIN_PDB=$(realpath "$2")
BOX_GRO=$(realpath "$3")
FORCEFIELD_DIR=$(realpath "$4")
CHAIN_COUNT=$5

GMX=${GMX:-gmx}
NTOMP=${NTOMP:-12}
GPU_ID=${GPU_ID:-0}
MAX_RETRIES=${MAX_RETRIES:-0}
RETRY_SLEEP=${RETRY_SLEEP:-5}
FF_NAME=$(basename "${FORCEFIELD_DIR}" .ff)
export GMXLIB=$(dirname "${FORCEFIELD_DIR}")
export OMP_NUM_THREADS=${NTOMP}

command -v "${GMX}" >/dev/null
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

cp -f "${BOX_GRO}" input_box.gro
cp -f "${PROJECT_DIR}/configs/first_dry_opt.mdp" opt.mdp
cp -f "${PROJECT_DIR}/configs/first_dry_annealing_11ns.mdp" annealing.mdp

if [[ ! -f topol_single_chain.top || ! -f single_chain_pdb2gmx.gro ]]; then
    "${GMX}" pdb2gmx \
        -f "${CHAIN_PDB}" \
        -o single_chain_pdb2gmx.gro \
        -p topol_single_chain.top \
        -ff "${FF_NAME}" \
        -water none \
        >pdb2gmx.log 2>&1
fi

python "${SCRIPT_DIR}/prepare_repeated_chain_topology.py" \
    --single-chain-gro single_chain_pdb2gmx.gro \
    --box-gro input_box.gro \
    --output-box-gro input_box_topology_order.gro \
    --source-topology topol_single_chain.top \
    --output-topology topol.top \
    --chain-count "${CHAIN_COUNT}" \
    --audit repeated_chain_topology_audit.json \
    >prepare_topology.log 2>&1

if [[ ! -f opt.gro ]]; then
    "${GMX}" grompp \
        -f opt.mdp -c input_box_topology_order.gro -p topol.top -o opt.tpr -maxwarn 1 \
        >opt_grompp.log 2>&1
    "${GMX}" mdrun \
        -ntmpi 1 -ntomp "${NTOMP}" -deffnm opt \
        -nb gpu -pme cpu -bonded cpu -cpt 4 -v -gpu_id "${GPU_ID}" \
        >opt_mdrun.stdout 2>&1
fi

if [[ ! -f annealing.tpr ]]; then
    "${GMX}" grompp \
        -f annealing.mdp -c opt.gro -p topol.top -o annealing.tpr -maxwarn 1 \
        >annealing_grompp.log 2>&1
fi

attempt=0
while [[ ! -f annealing.gro ]]; do
    attempt=$((attempt + 1))
    checkpoint=()
    if [[ -f annealing.cpt ]]; then
        checkpoint=(-cpi annealing.cpt)
    fi
    if "${GMX}" mdrun \
        -ntmpi 1 -ntomp "${NTOMP}" -deffnm annealing \
        -nb gpu -pme gpu -bonded gpu -cpt 1.5 \
        "${checkpoint[@]}" -v -gpu_id "${GPU_ID}" \
        >>annealing_mdrun.stdout 2>&1; then
        break
    fi
    if (( MAX_RETRIES > 0 && attempt >= MAX_RETRIES )); then
        echo "Annealing failed after ${attempt} attempts" >&2
        exit 1
    fi
    sleep "${RETRY_SLEEP}"
done

python -c 'import json; from pathlib import Path; p=Path("first_dry_relaxation_complete.json"); p.write_text(json.dumps({"accepted": Path("opt.gro").is_file() and Path("annealing.gro").is_file(), "opt_gro": "opt.gro", "annealing_gro": "annealing.gro", "checkpoint": "annealing.cpt", "ntomp": int('"${NTOMP}"'), "gpu_id": "'"${GPU_ID}"'", "annealing_attempts_this_invocation": int('"${attempt}"')}, indent=2)+"\n")'
