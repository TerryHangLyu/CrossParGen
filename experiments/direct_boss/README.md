# Direct BOSS >200-atom experiment

This directory preserves the isolated evidence and regression tools for the
experimental CrossParGen `boss-direct` backend. The path invokes no LigParGen runtime
for the >200-atom target:

```text
RDKit molecule -> atomtyping-disabled autozmat -> typeQLJ (QM=N)
-> typed BOSS ZMAT -> BOSS 5.1 mode 711/FULLM -> strict graph audit
```

The target is n-octacontane (`C80H162`, 242 atoms). The control is n-decane
(`C10H22`, 32 atoms). Semiempirical charges are intentionally not requested;
the BOSS parameter header uses the classical `0.00 0 0 0` setting. The zero
charges in this experiment are placeholders for later CrossParGen RESP replacement.

BOSS-generated output and parameter fixtures are intentionally not
redistributed in the public source tree. The unit tests skip those numerical
regressions unless `CROSSPARGEN_BOSS_REFERENCE_DIR` points to an authorized local
copy. The molecular input files and all scripts needed to regenerate the
evidence remain public.

## Reproduce

Activate an environment containing RDKit, then run:

```bash
export BOSSdir=/path/to/boss
export LIGPARGEN_EXE=/path/to/ligpargen
./run_experiment.sh
```

Override `LIGPARGEN_EXE`, `PYTHON_EXE`, or `EXPERIMENT_RUN_ROOT` when needed.
Each default run uses a new timestamped output directory. Historical accepted
outputs are retained outside the public repository under their original
`runs/reproduction_final_v2/` and `backend_regressions_20260916_v10/` labels.

## Files

- `generate_test_molecules.py`: deterministic C10 and extended C80 structures.
- `run_direct_boss.sh`: no-QM direct BOSS-package workflow.
- `filter_zmat_variable_torsions.py`: removes coordinate-only torsions.
- `build_typed_zmat.py`: injects typeQLJ class/LJ records as local BOSS types.
- `audit_direct_boss.py`: graph coverage, control, and GROMACS conversion audit.
- `collect_local_evidence.py`: checksums of local BOSS/LigParGen evidence.
- `run_backend_regressions.py`: formal 11-domain direct-backend regression.
- `compare_pvp_ligpargen_reference.py`: numeric PVP reference comparison.
- `DIRECT_BOSS_GT200_AUDIT.md`: conclusions, limitations, and evidence map.
