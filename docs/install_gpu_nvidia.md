# NVIDIA GPU Installation

## Responsibility Boundary

The host user or administrator installs the NVIDIA kernel driver. A usable
GPU host must pass `nvidia-smi -L`. If no suitable system GROMACS is present,
the host user or administrator also installs or loads a CUDA Toolkit containing
`nvcc`. CrossParGen does not install the driver or CUDA Toolkit.

The default installer first reuses a qualified site-provided CUDA/thread-MPI
GROMACS. If none exists, it compiles GROMACS 2024.5 into `crosspargen-gpu` against
the host CUDA Toolkit. If neither exists, installation stops and reports
`cuda_toolkit_not_found`; it does not silently install CUDA with Conda.
`crosspargen-lammps`
contains CUDA-enabled LAMMPS and its matching OpenMPI/NumPy/CUDA runtime stack.
The same `lmp` executable can run CPU styles or select GPU package styles at
launch time. The split is required
because the current LAMMPS Python build requires NumPy 2.4.6 or newer while
Foyer 1.1.0 requires NumPy below 2.3. Pip installs only CrossParGen into `crosspargen-gpu`.

## Installation

### Default: Host-Tools-First Bootstrap

From the source directory:

```bash
bash scripts/install_crosspargen_host_gpu.sh
conda activate crosspargen-gpu
```

The script creates or updates `crosspargen-gpu` from `environment-gpu-host.yml`,
installs this source tree, runs the GROMACS bootstrap, and creates or updates
the fixed-name `crosspargen-lammps` sidecar from `environment-lammps.yml`. It then
runs a managed dry2d doctor check across both environments. The user activates
only `crosspargen-gpu`.

The GROMACS stage runs:

```bash
crosspargen bootstrap-gromacs --execute
```

For a typing/QM-only installation, skip the LAMMPS sidecar explicitly:

```bash
CROSSPARGEN_SKIP_LAMMPS=1 bash scripts/install_crosspargen_host_gpu.sh
```

For a CPU-only LAMMPS sidecar while retaining the same automatic runtime
resolution name:

```bash
CROSSPARGEN_LAMMPS_ENV_FILE=environment-lammps-cpu.yml \
  bash scripts/install_crosspargen_host_gpu.sh
```

Discovery order covers explicit CLI values, `CROSSPARGEN_GMX`, `PATH`, and an
environment module. Default module discovery tries both case-sensitive names
`GROMACS` and `gromacs`. CUDA discovery covers `--cuda-root`,
`CUDAToolkit_ROOT`, `CUDA_HOME`, `CUDA_PATH`, `EBROOTCUDA`, `nvcc`, standard
installation paths, and an environment module. Site-specific modules can be
selected before installation:

```bash
export CROSSPARGEN_GROMACS_MODULE=GROMACS/2024.4-foss-2023b-CUDA-12.4.0
export CROSSPARGEN_CUDA_MODULE=CUDA/12.4.0
bash scripts/install_crosspargen_host_gpu.sh
```

To deliberately test the source-build branch on a host that already has
GROMACS, use a separate environment name:

```bash
export CROSSPARGEN_ENV_NAME=crosspargen-gpu-source-test
export CROSSPARGEN_FORCE_GROMACS_SOURCE_BUILD=1
export CROSSPARGEN_CUDA_MODULE=CUDA/12.4.1
bash scripts/install_crosspargen_host_gpu.sh
```

This maps to `bootstrap-gromacs --force-source-build` and skips all system
GROMACS candidates without hiding executables or modifying `MODULEPATH`.

A reused system build must report GROMACS 2024.x or newer, `GPU support:
CUDA`, and `MPI library: thread_mpi`. A source build requires CMake 3.18.4 or
newer, a C++17 compiler, and CUDA 11.0 or newer; CUDA 11.3 is rejected because
of the documented compiler defect. The final CMake configure is the
authoritative CUDA/compiler compatibility probe. The source build uses
`GMX_GPU=CUDA`, `GMX_MPI=OFF`, `GMX_THREAD_MPI=ON`, `GMX_OPENMP=ON`, and an
external FFTW installed in the Conda environment.

If CUDA came from a site module, CrossParGen installs a small `gmx` wrapper that
loads that CUDA module only in the GROMACS child process. If CUDA came from a
normal filesystem prefix, the Conda activation hook records `CUDA_HOME`,
`CUDAToolkit_ROOT`, and the corresponding runtime-library path. This preserves
runtime access to the same Toolkit used at build time without allowing a site
module's Python stack to replace CrossParGen's interpreter.

The official GROMACS 2024.5 archive is verified against SHA256
`fecf06b186cddb942cfb42ee8da5f3eb2b9993e6acc0a2f18d14ac0b014424f3`.
Every decision, rejected candidate, configure output, and installed-binary
verification is written to `crosspargen_gromacs_bootstrap.json`.

For inspection without changing the environment:

```bash
crosspargen bootstrap-gromacs --out crosspargen_gromacs_bootstrap.json
```

When both GROMACS and CUDA are absent, the command exits nonzero and records
`blocker: cuda_toolkit_not_found`. Install or load CUDA, then rerun it.

Foyer depends on OpenMM, and conda-forge's Linux OpenMM build still installs a
limited CUDA runtime subset (currently NVRTC and cuFFT). This is independent of
the GROMACS policy and is not a complete CUDA Toolkit because it does not
provide `nvcc`.

### Manual Portable Conda GPU GROMACS

From the CrossParGen source directory:

```bash
mamba env create -f environment-gpu-nvidia.yml
mamba env create -f environment-lammps.yml
conda activate crosspargen-gpu
python -m pip install --no-build-isolation --no-deps -e .
```

The portable main-environment profile is retained as an explicit manual
contingency and is not selected by `install_crosspargen_host_gpu.sh` or
`bootstrap-gromacs`. The LAMMPS definition is the same sidecar definition used
automatically by the default installer. These files deliberately select:

- `gromacs=2024.5=nompi_cuda_*` with `cudatoolkit=11.8`: the newest conda-forge
  patch release that retains the compact CUDA 11.8 dependency model. It is one
  patch newer than the GROMACS 2024.4 runtime exercised by CrossParGen's membrane
  workflows, is suitable for one-node `-ntmpi 1 -ntomp N` execution, and avoids
  the full CUDA development/Nsight dependency stack required by 2025+ builds.
- `lammps=2025.07.22=cuda129_py311*_mpi_openmpi_*`: CUDA/OpenMPI LAMMPS. CrossParGen
  uses one MPI rank for one GPU and selects `soft/gpu`; it can still execute
  ordinary CPU styles from the same binary.
- `cuda-version=12.9`: a reproducible user-space CUDA runtime compatible with
  the selected LAMMPS build. The host NVIDIA kernel driver remains external.
- `cuda-cudart=12.9`: the explicit CUDA Runtime package supplying
  `libcudart.so.12`; `cuda-version` alone is only a solver constraint and does
  not install this shared library.
- `openmpi=5`: supplies `mpiexec` from the same solve as LAMMPS.
- `intermol=0.1.2`: supplies the GROMACS-to-LAMMPS conversion module to the
  same Python interpreter that runs CrossParGen.

The build pins are intentional reproducibility pins. They should be updated
only after the doctor checks and cleanup regression tests pass with the new
builds. The CUDA 11.8 runtime archive is still substantial (approximately
682 MB), but it is much smaller than the multi-gigabyte complete CUDA toolkit
pulled by current GROMACS releases.

An opt-in latest/full profile is available:

```bash
conda env create -f environment-gpu-nvidia-latest.yml
```

It creates `crosspargen-gpu-latest` with GROMACS 2026.3 and the full CUDA 12.9
toolkit/Nsight dependency stack. This is not recommended as the first-time
default unless a newer GROMACS feature is required.

For a CPU-only host, create the sidecar from the fallback file instead:

```bash
mamba env create -f environment-lammps-cpu.yml
```

## Portable-Profile Verification

```bash
crosspargen doctor \
  --profile gpu-dry2d \
  --require-managed-env-tools \
  --strict \
  --out crosspargen_gpu_doctor.json
```

This gate checks that `gmx`, `lmp`, and `mpiexec` are present, records their
resolved absolute paths, requires GROMACS to come from `crosspargen-gpu` and the
LAMMPS/MPI pair to come from one `crosspargen-lammps` prefix, verifies that GROMACS
reports the CUDA backend, and checks that an NVIDIA GPU is visible. The dry2d
profile additionally requires the LAMMPS executable to report a GPU or
KOKKOS accelerator implementation of `pair_style soft`. The dry2d workflow
writes the same executable and accelerator
provenance to `runtime_executables_audit.json` before starting expensive work.

## Runtime Selection

The default resolution order is:

1. explicit CLI option;
2. `CROSSPARGEN_GMX`, `CROSSPARGEN_LAMMPS`, or `CROSSPARGEN_MPIEXEC`;
3. the managed sibling `crosspargen-lammps` environment for LAMMPS/MPI;
4. the active conda environment's `bin` directory;
5. ordinary `PATH` lookup, including site modules.

The sidecar is not activated during a workflow. The CrossParGen Python process stays
inside `crosspargen-gpu`; every cleanup round launches the already-resolved absolute
paths to `crosspargen-lammps/bin/lmp` and its matching `mpiexec`, then returns to the
same process and calls `gmx` from `crosspargen-gpu`. No repeated `conda activate`,
`conda deactivate`, or `conda run` occurs in the geometry-repair loop.

The normal portable command therefore needs no executable paths:

```bash
crosspargen dry2d-build \
  --package-dir /path/to/package \
  --run-dir /path/to/run \
  --system-label SYSTEM \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing
```

`--lammps-acceleration auto` is the default. It prefers the LAMMPS GPU package,
then KOKKOS-CUDA, and otherwise uses a statically verified CPU-only executable.
An accelerator runtime failure is a hard stop: CrossParGen does not immediately
start CPU MPI ranks after a failed CUDA initialization. Submit a fresh explicit
CPU run instead. Explicit CPU mode may use a CUDA-linked MPI executable, but it
adds no accelerator flags and applies child-only `CUDA_VISIBLE_DEVICES`, Open
MPI, and UCX isolation; this does not alter the parent environment used by later
GROMACS stages:

```bash
crosspargen dry2d-build ... --lammps-acceleration gpu --lammps-gpu-id 0
crosspargen dry2d-build ... --lammps-acceleration cpu
```

Site-provided executables remain supported through explicit options or the
`CROSSPARGEN_*` variables.  Mixing a conda LAMMPS with a host `mpiexec`, or the
reverse, is rejected before cleanup because that combination previously caused
PMI/PMIx runtime failures.
