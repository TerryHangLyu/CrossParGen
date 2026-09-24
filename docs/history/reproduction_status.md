# Mainline Reproduction Status

Status date: 2026-07-18

## Passed Execution Runs

### PS-DVB Without Cleanup

Command:

```bash
module load GROMACS
python -m xpoly_mainline.cli reproduce ps-dvb \
  --project-root /path/to/xpoly-workspace \
  --out-dir runs/reproduce/ps_dvb_no_cleanup
```

Result:

- passed: true
- fragment replacement: 120 fragments, 480 endpoints
- `pdb2gmx`: completed
- special-bond check: checked 480, missing 0
- PS-DVB RESP/RTP charge constraint: net charge 0, RTP charge audit clean

Evidence:

- `runs/reproduce/ps_dvb_no_cleanup/reproduce_ps_dvb_audit.json`

### PS-DVB With Pre-Cleanup Relief And Final QC

Command:

```bash
module load GROMACS
python -m xpoly_mainline.cli reproduce ps-dvb \
  --project-root /path/to/xpoly-workspace \
  --out-dir runs/reproduce/ps_dvb_preclean_relief_probe \
  --execute-cleanup \
  --timeout-s 1200
```

Result:

- passed: true
- fragment replacement: 120 fragments, 480 endpoints
- `pdb2gmx/specbond`: checked 480, missing 0
- corrected rigidfit uses the run-local `ps_dvb_insertion_map.csv`
- pre-cleanup preparation copied the reviewed PS-DVB MDP files and ran:
  `conf_pdv_rigidfit.gro -> direct EM -> relief1 -> EM -> relief2`
- cleanup start: `mainline_ps_dvb_preclean_relief2.gro`
- pre-cleanup QC: `missing_params=0`, `bond_fail_count=0`,
  `piercing_count=0`
- final QC: `missing_params=0`, `bond_fail_count=0`, `piercing_count=0`
- final GROMACS L-BFGS: `Fmax=99.518845`
- cleanup rounds used: 0
- LAMMPS used: no; the pre-cleanup geometry was already clean enough for final
  ordinary EM

Evidence:

- `runs/reproduce/ps_dvb_preclean_relief_probe/reproduce_ps_dvb_audit.json`
- `runs/reproduce/ps_dvb_preclean_relief_probe/ps_dvb_precleanup_relax_audit.json`
- `runs/reproduce/ps_dvb_preclean_relief_probe/mainline_ps_dvb_cleanup_audit.json`

### 20260702 Without Cleanup, Fast Selector Probe

Command:

```bash
module load GROMACS
python -m xpoly_mainline.cli reproduce 20260702 \
  --project-root /path/to/xpoly-workspace \
  --out-dir runs/reproduce/regression_20260702_quota1_no_cleanup \
  --timeout-s 240 \
  --quota-trials 1
```

Result:

- passed: true
- fragment replacement: 120 fragments, 480 endpoints
- `pdb2gmx/specbond`: checked 480, missing 0
- 20260702 crosslinked fragment net charge: +2

Evidence:

- `runs/reproduce/regression_20260702_quota1_no_cleanup/reproduce_20260702_audit.json`

### 20260702 With Cleanup, Fast Selector Probe

Command:

```bash
module load GROMACS
python -m xpoly_mainline.cli reproduce 20260702 \
  --project-root /path/to/xpoly-workspace \
  --out-dir runs/reproduce/regression_20260702_quota1_with_cleanup_np1 \
  --execute-cleanup \
  --timeout-s 1200 \
  --quota-trials 1
```

Result:

- passed: true
- fragment replacement: 120 fragments, 480 endpoints
- `pdb2gmx/specbond`: checked 480, missing 0
- crosslinked fragment charge constraint: +2
- cleanup rounds used: 2
- total ring-push events: 173
- final GROMACS L-BFGS: `Fmax=473.80289`
- final QC: `missing_params=0`, `bond_fail_count=0`, `piercing_count=0`
- final max bond-length deviation: `0.06376489162712357 A`

Environment note:

- conda LAMMPS was run as one rank through `--lammps-np 1`.
- A previous `--lammps-np 8` probe failed before QC because conda LAMMPS
  reported an MPI PMI/PMIx mismatch under `mpiexec -n 8`.

Evidence:

- `runs/reproduce/regression_20260702_quota1_with_cleanup_np1/reproduce_20260702_audit.json`
- `runs/reproduce/regression_20260702_quota1_with_cleanup_np1/sample_00/mainline_20260702_cleanup_summary.json`
- `runs/reproduce/regression_20260702_quota1_with_cleanup_np1/sample_00/mainline_20260702_cleanup_final_em.gro`

## Failed Or Incomplete Execution Runs

### 20260702 Without Cleanup, Full Historical Selector Settings

Command used the historical `quota_trials=80` selector settings and a 600 s
timeout.

Result:

- passed: false
- failed stage: `xlink_full_pipeline.py`
- returncode: 124
- status: timeout
- last recorded command:
  `xlink_full_pipeline.py --n_links 120 ... --quota_trials 80 ...`

Interpretation:

The old one-piece 20260702 pipeline can reproduce the build when the selector is
made cheap (`quota_trials=1`), but the historical 80-trial selector did not
return within 600 s in this mainline probe.  The mainline should split this
selector into auditable substeps or support replaying a reviewed selection plan.

Evidence:

- `runs/reproduce/regression_20260702_no_cleanup/stage_regression_20260702.json`
- `runs/reproduce/regression_20260702_no_cleanup/reproduce_20260702_audit.json`

### 20260702 With Cleanup, Multi-Rank Conda LAMMPS Probe

The `quota_trials=1` build and topology stages passed, but the cleanup failed
when conda LAMMPS was launched through `mpiexec -n 8`.

Result:

- passed: false
- failing command:
  `mpiexec -n 8 /path/to/miniconda3/bin/lmp -in mainline_20260702_cleanup_r1_soft_soft.input`
- returncode: 16
- LAMMPS stdout reported an unsupported PMI/PMIx runtime mismatch

Interpretation:

This is an execution-environment failure, not a geometry or topology failure.
The passing run above uses the historical known-good setting `--lammps-np 1`.

Evidence:

- `runs/reproduce/regression_20260702_quota1_with_cleanup/reproduce_20260702_audit.json`
- `runs/reproduce/regression_20260702_quota1_with_cleanup/sample_00/mainline_20260702_cleanup_r1_soft_intermol/mainline_20260702_cleanup_r1_soft_lammps.stdout`

### PS-DVB With Cleanup, Bad-Start Probe Before Rigidfit Fix

Command used non-sandbox execution because conda LAMMPS requires MPI/UCX access
that is blocked by the sandbox.

Result:

- passed: false
- failed stage: cleanup
- returncode: 124
- status: timeout
- timeout: 1200 s
- LAMMPS environment issue was fixed by using conda `LD_LIBRARY_PATH`.
- Cleanup reached at least round 6 but did not become clean before timeout.

Observed round-level QC after LAMMPS soft:

| round | bond_fail_count | piercing_count |
| ---: | ---: | ---: |
| 1 | 212 | 104 |
| 2 | 212 | 92 |
| 3 | 212 | 92 |
| 4 | 209 | 91 |
| 5 | 211 | 93 |
| 6 | 209 | 89 |

Interpretation:

This failed run exposed a mainline wrapper bug: the rigidfit stage did not pass
the fresh run's `ps_dvb_insertion_map.csv`, so the old script defaulted to
`ps_dvb_crosslink_20260713/work_ps_dvb/ps_dvb_insertion_map.csv`.  After that
was corrected, the rigidfit endpoint-error maximum matched the old accepted
`spacing4` branch (`6.701212 A`), and the corrected pre-cleanup relief run above
passed final QC.

Evidence:

- `runs/reproduce/ps_dvb_with_cleanup_unsandboxed/reproduce_ps_dvb_audit.json`
- `runs/reproduce/ps_dvb_with_cleanup_unsandboxed/stage_cleanup_ps_dvb.json`

## Environment Notes

- `module load GROMACS` exposes GROMACS 2024.4 with CUDA support.
- `module load LAMMPS` still fails because `libfcs4fortran.so.0` is missing.
- conda LAMMPS exists at `/path/to/miniconda3/bin/lmp`.
- conda LAMMPS needs:

```bash
export LD_LIBRARY_PATH=/path/to/miniconda3/envs/cp2k_2026/lib:/path/to/miniconda3/lib:$LD_LIBRARY_PATH
```

- conda LAMMPS MPI/UCX initialization fails inside the Codex sandbox, but works
  in non-sandbox execution.
