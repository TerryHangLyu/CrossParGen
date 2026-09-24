# Running xpoly From An External Shell

Date: 2026-08-24

## NVIDIA GPU Installation

```bash
export XPOLY_WORKSPACE=/path/to/xpoly-workspace
cd "$XPOLY_WORKSPACE/xpoly_mainline_20260828"
bash scripts/install_xpoly_host_gpu.sh
conda activate xpoly-gpu
xpoly-mainline doctor --profile gpu-dry2d --require-managed-env-tools --strict
```

The installer creates both the main `xpoly-gpu` environment and the managed
`xpoly-lammps` sidecar. The sidecar is not activated manually.

The project is installed in editable mode, so either
entry point works from any directory:

```bash
xpoly-mainline --help
python -m xpoly_mainline.cli --help
```

Editable installation means code changes under `xpoly_mainline_20260828/` are
used immediately; reinstalling after every source edit is unnecessary.

## Verify The External Programs

```bash
python --version
xpoly-mainline --help >/dev/null
xpoly-mainline doctor --profile gpu-dry2d --require-managed-env-tools --strict
gmx --version | head
lmp -help | head
mpiexec --version | head
nvidia-smi -L
```

`ORCA` does not implement a normal `--help` option. Invoking it without an
input is only an executable check; a real ORCA calculation must use an input
file and should be launched through its absolute path.

## Run A Chemistry-Input Command

Use an absolute output path when invoking xpoly from outside the source tree:

```bash
export RUN_ROOT="$XPOLY_WORKSPACE/external_runs/pyridine_series_20260824"
export PYRIDINE_REFERENCE_RTP="$XPOLY_WORKSPACE/20260702/10Q5.ff"
mkdir -p "$RUN_ROOT"

xpoly-mainline copolymer-input \
  --name 181 \
  --CRU \
    '[*]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccccc1)C[*]' \
  --branching-residue '[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]' \
  --branching-index 1 2 3 4 5 6 7 8 \
  --crosslinker '[*:1]CC(O)OCCOCCOCCOCCOCCOCCOC(O)C[*:2]' \
  --CU-charge 0 0 0 0 0 0 0 0 0 0 \
  --starting-cap H \
  --resp-cap \
    '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' \
    '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' \
  --ending-cap H \
  --crosslinker-charge 2 \
  --run-foyer \
  --out-dir "$RUN_ROOT/system181/package"
```

Inspect the command result before starting QM:

```bash
find "$RUN_ROOT/system181/package" -maxdepth 2 -type f | sort
python -m json.tool "$RUN_ROOT/system181/package/chemical_input_audit.json" | less
```

## Expensive Stages

The CU/state production stages are separate commands. Do not launch them until
the chemistry-input audit has been inspected:

```bash
xpoly-mainline copolymer-cu-state-typing \
  --package-dir "$RUN_ROOT/system181/package" \
  --run-foyer \
  --reference-rtp-dir "$PYRIDINE_REFERENCE_RTP"

xpoly-mainline copolymer-cu-state-resp \
  --package-dir "$RUN_ROOT/system181/package" \
  --execute \
  --orca "$ORCA_EXE" \
  --max-parallel 4 \
  --nprocs-override 8

xpoly-mainline copolymer-cu-state-forcefield \
  --package-dir "$RUN_ROOT/system181/package"

xpoly-mainline copolymer-cu-state-gromacs-package \
  --package-dir "$RUN_ROOT/system181/package"
```

Each new model is executed in two resumable stages: gas-phase B3LYP
optimization/frequency followed by a gas-phase
`B3LYP/6-311++G(d,p)` ORCA-native RESP single point. The Opt/Freq basis is
`6-31+G(d,p)` when the model contains a formal negative atom and
`6-31G(d,p)` otherwise. Do not reuse older SMD outputs into these packages;
the normalized protocol gate rejects that mismatch.

The reference RTP option is required for this historical pyridinium benchmark
because the bundled Foyer OPLS-AA SMARTS do not completely cover its positively
charged aromatic C/N environments. It is an explicit, audited state-library
fallback, not permission to reuse these RTP types for unrelated chemistry.
Foyer remains responsible for uniquely matched neutral/new environments.

The full membrane target uses total CU count, not CRU count:

```bash
xpoly-mainline dry2d-build \
  --package-dir "$RUN_ROOT/system181/package" \
  --run-dir "$RUN_ROOT/system181/dry2d" \
  --system-label 181 \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --candidate-index 0 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing
```

This command can run for a long time. Run it in `tmux` or `screen`, preserve
the terminal log with `tee`, and do not launch the 181, 271, and 361 formal
membranes simultaneously unless CPU/GPU/ORCA allocation has been planned.

Example:

```bash
tmux new -s xpoly181
set -o pipefail
xpoly-mainline dry2d-build ... 2>&1 | tee "$RUN_ROOT/system181/dry2d_run.log"
```

## Reinstall On Another Machine

Use the same host-tools-first installer on another machine:

```bash
cd /path/to/xpoly_mainline_20260828
bash scripts/install_xpoly_host_gpu.sh
conda activate xpoly-gpu
xpoly-mainline doctor --profile gpu-dry2d --require-managed-env-tools --strict
```

The installer first reuses a qualified system GROMACS. Otherwise it builds
GROMACS 2024.5 into `xpoly-gpu` using a host CUDA Toolkit. If neither is
present, it stops and asks the user to install/load CUDA; it does not install a
Conda CUDA Toolkit automatically. The NVIDIA kernel driver and licensed ORCA
executable remain host-provided. LAMMPS remains in the separate,
dependency-compatible CUDA/OpenMPI sidecar. On a CPU-only host, use
`environment-lammps-cpu.yml`.
