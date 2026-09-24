# Requirements Matrix

Status date: 2026-07-18

## Objective-Derived Requirements

| Requirement | Current evidence | Status |
| --- | --- | --- |
| Create a clean new mainline folder | `crosspargen_20260718/` | done |
| Do not modify old validated folders | all generated files are under `crosspargen_20260718/` | done for current stage |
| Use `goal_20260713_1` as behavioral template | `configs/mainline_reference_workflows.json`, `docs/mainline_architecture.md`, `runs/reference_snapshot/goal_20260713_1.md` | done |
| Treat dated folders as reference implementations | `crosspargen/references.py`, `crosspargen/snapshot.py` | done |
| Refactor in small modules | `audit.py`, `criteria.py`, `references.py`, `evidence.py`, `workflows.py`, `snapshot.py`, `run_manifest.py`, `cli.py` | started |
| Every major step emits JSON/CSV audits | `runs/reference_evidence_audit.json`, `runs/workflow_blueprints/*.json`, `runs/workflow_blueprints/workflow_stage_table.csv`, `runs/reference_snapshot/reference_snapshot_manifest.csv` | started |
| Reproduce PS-DVB behavior | read-only evidence passes; native mainline execution with pre-cleanup relief passes in `runs/reproduce/ps_dvb_preclean_relief_probe/reproduce_ps_dvb_audit.json` | done for current PS-DVB target |
| Reproduce 20260702 regression behavior | read-only evidence passes; mainline execution with `quota_trials=1` and cleanup passes in `runs/reproduce/regression_20260702_quota1_with_cleanup_np1/reproduce_20260702_audit.json` | done for fast-selector regression |
| Fragment replacement represented in mainline | workflow blueprints specify inputs, outputs, references, acceptance; `crosspargen/replacement.py` audits PS-DVB and 20260702 replacement outputs; `reproduce` executes PS-DVB and 20260702 fast-selector replacement into mainline runs | partial |
| RESP/charge handling represented in mainline | PS-DVB net charge `0`, 20260702 net charge `+2` encoded in blueprints/config and checked by `audit-native-regressions` | partial |
| RTP/specbond/pdb2gmx represented in mainline | `crosspargen/topology.py` checks PS-DVB and 20260702 special bonds from topology/insertion maps; `reproduce` has generated fresh PS-DVB and 20260702 fast-selector topologies in mainline run dirs | partial |
| Cleanup and final QC represented in mainline | `crosspargen/cleanup.py` normalizes PS-DVB, 20260702, and 50/50 cleanup summaries against strict QC; PS-DVB and 20260702 mainline executions now reach accepted final QC | partial |

## Current Verification

Commands run from `crosspargen_20260718/`:

```bash
python -m crosspargen.cli audit-references \
  --project-root /path/to/crosspargen-workspace \
  --out runs/reference_evidence_audit.json

python -m crosspargen.cli init-run \
  --name ps_dvb_regression \
  --project-root /path/to/crosspargen-workspace

python -m crosspargen.cli write-blueprints \
  --out-dir runs/workflow_blueprints

python -m crosspargen.cli snapshot-references \
  --project-root /path/to/crosspargen-workspace \
  --out-dir runs/reference_snapshot

python tests/run_smoke_tests.py

python -m crosspargen.cli audit-native-regressions \
  --project-root /path/to/crosspargen-workspace \
  --out-dir runs/native_regression_audit
```

Results:

- reference evidence audit: passed
- run manifest initialization: passed
- workflow blueprint generation: passed
- reference snapshot with SHA256 manifest: passed
- standard-library smoke tests: passed
- mainline native regression audit: passed
- PS-DVB mainline reproduction without cleanup: passed
- 20260702 mainline reproduction without cleanup using `quota_trials=1`: passed
- PS-DVB full cleanup reproduction with corrected rigidfit map and pre-cleanup relief: passed
- PS-DVB earlier full cleanup bad-start probe: failed by timeout; diagnosed as a rigidfit wrapper input-map bug and preserved in `docs/history/reproduction_status.md`
- 20260702 full cleanup reproduction using `quota_trials=1` and single-rank conda LAMMPS: passed
- 20260702 multi-rank conda LAMMPS probe: failed with a PMI/PMIx mismatch under `mpiexec -n 8`
- `python -m compileall crosspargen`: passed
- `python -m pytest -q`: not run because `pytest` is not installed in the current Python environment

## Next Implementation Step

The next stage should replace more read-only reference adapters with native
mainline implementations in this order:

1. Split the 20260702 selector from the old monolithic `xlink_full_pipeline.py`
   into auditable substeps, or add a reviewed-selection replay mode.  The fast
   `quota_trials=1` path now passes full cleanup; the historical
   `quota_trials=80` path remains too slow for the current wrapper.
2. Port the PS-DVB pre-cleanup relief stage into a more general reusable
   geometry-preparation module instead of keeping it only inside
   `reproduce.py`.
3. Continue decomposing the strict cleanup implementation now bundled under
   `pe_cc_smoke/` into smaller native `crosspargen` modules. The production
   runtime is self-contained and no longer reads a sibling development tree,
   but the compatibility modules intentionally preserve the validated legacy
   algorithm while this refactor proceeds.
4. Port RESP/RTP charge writing after the fragment-replacement and topology
   contracts are stable.
