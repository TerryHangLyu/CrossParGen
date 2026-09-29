# Portable Slurm deployment

`crosspargen slurm-bundle` packages the already validated local CrossParGen
installation for an offline Slurm server. It includes relocatable copies of:

- the main CrossParGen/GROMACS Conda environment;
- the xTB/GPU4PySCF/PySCF QM sidecar;
- the LAMMPS/OpenMPI sidecar;
- the current CrossParGen source, bundled cleanup runtime, compatibility entry
  point, configurations, and runtime scripts.

`bundle_manifest.json` records the complete and short Git commit plus whether
the tracked source worktree was dirty at packaging time. The runtime source
payload includes both `crosspargen/` and its required `pe_cc_smoke/` package;
because editable packages are intentionally omitted by `conda-pack`, neither
runtime may be inferred from the build host's source path.

It deliberately excludes user run directories, LigParGen/BOSS, and ORCA.
BOSS and ORCA have separate licensing/distribution requirements. A workflow
that needs either tool must configure it on the server or create its force-field
package locally before transfer.

## Build on the local workstation

Activate the validated main environment and run:

```bash
conda activate crosspargen-gpu

crosspargen doctor \
  --profile auto-dry2d \
  --require-managed-env-tools \
  --strict

crosspargen slurm-bundle \
  --out ./dist/crosspargen-slurm-bundle.tar
```

The uncompressed outer `.tar` is recommended because its three embedded Conda
archives are already gzip-compressed. The command writes a sibling
`.audit.json` containing the bundle hash and environment provenance.

If an older CrossParGen environment does not yet contain `conda-pack`, update it from
the current YAML or install only this packaging utility:

```bash
conda install -n crosspargen-gpu -c conda-forge conda-pack
```

## Install on the server

Upload the single archive to a persistent shared filesystem, then run:

```bash
tar -xf crosspargen-slurm-bundle.tar
cd crosspargen-slurm-bundle
bash install_on_server.sh /shared/path/crosspargen-runtime
source activate_crosspargen.sh
crosspargen doctor \
  --profile auto-dry2d \
  --require-managed-env-tools \
  --strict
```

The target does not need Conda or internet access. `install_on_server.sh`
verifies SHA256 hashes, extracts each environment, and runs `conda-unpack` to
rewrite its installation prefix.

## Submit

Create a persistent job directory on `/store`, copy `job_command.sh` into it,
and put the normal CrossParGen command there using relative package/run paths. Review
the site-specific `#SBATCH` lines in `submit_crosspargen.slurm`, then submit the
template while the current directory is the persistent job directory:

```bash
mkdir -p /store/users/$USER/crosspargen-jobs/system181
cp "$CROSSPARGEN_BUNDLE_ROOT/job_command.sh" /store/users/$USER/crosspargen-jobs/system181/
"$CROSSPARGEN_BUNDLE_ROOT/submit_crosspargen_job.sh" \
  /store/users/$USER/crosspargen-jobs/system181
```

If the submit host and compute node expose the same shared filesystem under
different mount points, give the wrapper both views. The wrapper validates the
submit-host paths locally, passes the compute-node paths as explicit batch
arguments, and sets Slurm's working directory to the compute-node job path:

```bash
CROSSPARGEN_COMPUTE_BUNDLE_ROOT=/store/users/$USER/path/to/crosspargen-slurm-bundle \
CROSSPARGEN_COMPUTE_JOB_DIR=/store/users/$USER/crosspargen-jobs/system181 \
  /scratch/shared/$USER/path/to/crosspargen-slurm-bundle/submit_crosspargen_job.sh \
  /scratch/shared/$USER/crosspargen-jobs/system181
```

The generated template requests one GPU and eight physical CPU threads. Every
job follows one transactional private-workspace lifecycle; users do not select
between scratch and in-place modes. The wrapper selects the workspace parent in
this order:

1. site-provided `CROSSPARGEN_SCRATCH_ROOT`;
2. Slurm-provided `SLURM_TMPDIR`;
3. writable `/scratch/$USER`;
4. `TMPDIR`, or `/tmp` when `TMPDIR` is unset.

It creates a unique `CrossParGen-$SLURM_JOB_ID.*` directory below that parent
and places four subtrees in it:

- `crosspargen-slurm-bundle/`: a job-local copy of the compressed bundle and
  application source;
- `runtime/`: environments unpacked from the local bundle archives;
- `work/`: the staged scientific job directory;
- `tmp/`: temporary files.

CrossParGen, Python, GROMACS, LAMMPS, imported modules, and shared libraries are
therefore loaded from the private workspace during the job. On the current
`/store` plus `/scratch` cluster this keeps repeated runtime metadata access off
the shared filesystem. On an all-local SSD cluster the same lifecycle simply
uses Slurm's local temporary directory or another local temporary root; no
scientific command changes. The job synchronizes `work/` back
with `rsync` on normal completion, command failure, `HUP`, `INT`, `TERM`, or
Slurm's five-minute `USR1` warning. A successful synchronization is required
before the complete per-job workspace tree, including the reproducible bundle
and runtime copies, is removed. If synchronization fails, the workspace tree is
retained and the batch job exits with status 74.

Slurm stdout and stderr remain in the persistent job directory under
`slurm_logs/`; that directory is excluded from both staging and synchronization
so an exit-time `rsync` cannot replace a log file that Slurm is still writing.

The template uses one Slurm task with `--cpus-per-task=8`. Open MPI otherwise
may expose only the single Slurm task as one launch slot even though the process
cpuset contains eight reserved physical cores. CPU LAMMPS therefore first
validates eight distinct physical cores in the current affinity set, then
excludes Open MPI's Slurm RAS task-slot inference, declares exactly eight slots
on `SLURMD_NODENAME`, and starts eight wrapped ranks. It does not use
`OVERSUBSCRIBE`; each rank is subsequently pinned and audited, and any request
exceeding the allocated physical cores fails before launch.

Use the bundle's graceful cancellation command for a user-requested stop:

```bash
"$CROSSPARGEN_BUNDLE_ROOT/cancel_crosspargen_job.sh" JOB_ID
```

It sends `USR1` only to the Slurm batch shell. The handler terminates the
computation process group, allows up to 120 seconds for checkpoint-aware tools
to stop, then performs the same final sync and cleanup. Override the grace
period with `CROSSPARGEN_STOP_GRACE_SECONDS` when submitting if needed. A plain
`scancel JOB_ID` sends `TERM` and is also handled, but the site
may send `SIGKILL` after its configured `KillWait`; a large final transfer may
not finish within that interval. No shell trap can guarantee recovery after
`SIGKILL`, compute-node failure, power loss, or simultaneous loss of the shared
filesystem. Long workflows should retain their own durable scientific
checkpoints in addition to this exit-time synchronization.

The selected workspace filesystem must have enough free space for the compressed bundle,
all three unpacked environments, temporary extraction data, and the scientific
work directory at the same time. None of the local bundle/runtime copies are
copied back because they are reproducible from the persistent bundle.

If the server exposes CUDA through environment modules:

```bash
CROSSPARGEN_CUDA_MODULE=CUDA/12.4 \
  "$CROSSPARGEN_BUNDLE_ROOT/submit_crosspargen_job.sh" \
  /store/users/$USER/crosspargen-jobs/system181
```

The batch script performs strict compute-node doctor checks before running the
job. By default, `gromacs-gpu-dry2d` requires a visible allocated GPU and a
CUDA-enabled GROMACS build. GROMACS and LAMMPS acceleration are independent. If
the bundle has a CUDA-linked LAMMPS executable but no verified GPU soft style or
separate CPU-only executable, the production command must request
`--lammps-acceleration cpu`. The explicit CPU mode applies stage-local CUDA
isolation and uses the audited multi-rank CPU path while GROMACS still uses the
allocated GPU. `auto` fails closed in this configuration instead of silently
using a CUDA-linked executable as a CPU fallback. Set
`CROSSPARGEN_GPU_DOCTOR_PROFILE=gpu-dry2d` only when LAMMPS GPU acceleration is
also mandatory. Set `CROSSPARGEN_REQUIRE_GPU=0` only for an intentional CPU-only
job and update the `#SBATCH` resources. A successful login-node check does not
establish GPU visibility inside a Slurm allocation.

The default `--mem=32G` mirrors a GROMACS-only production job. A one-command
workflow that also performs large RESP/QM models may require 64--128 GB; adjust
the Slurm memory request to the selected chemistry before submission.

## Compatibility boundary

The bundle is binary relocation, not a container. The server must have:

- the same CPU architecture and the SIMD instruction set recorded in
  `bundle_manifest.json` (the current local GROMACS build reports AVX2_256);
- a compatible Linux/glibc baseline;
- Slurm;
- an NVIDIA driver new enough for the bundled CUDA 12 binaries when GPU paths
  are used;
- sufficient shared storage (the installed environments are several GB).

For a different architecture, an older glibc host, or a materially different
GPU software stack, recreate the Conda environments on that server instead of
using the binary bundle. Singularity/Apptainer remains the stronger option when
the cluster supports containers and maximal OS-level reproducibility is needed.
