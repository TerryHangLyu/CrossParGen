# GPU4PySCF RESP Backend

## Default route

The automatic chemistry-to-membrane command now uses:

```text
chemical input
-> Foyer atom typing
-> bonded-parameter coverage gate
-> GFN2-xTB charged-fragment preoptimization
-> GPU4PySCF gas-phase B3LYP Opt/Freq
-> GPU4PySCF gas-phase B3LYP/6-311++G(d,p) ESP
-> hyperbolic RESP fit
-> existing CrossParGen equivalence and retained-fragment charge projection
-> three-decimal residue charges
-> GROMACS package
-> dry2d build
```

The Opt/Freq basis remains `6-31G(d,p)` for neutral/cationic models and
`6-31+G(d,p)` when the model contains a formal negative center. The ESP grid
uses the established ORCA-compatible CHELPG settings: 0.30 A spacing and a
2.80 A point cutoff. No implicit solvent is used.

## Fallback policy

`--qm-backend auto` is the default. Each model has an independent audit and
checkpoint directory under `cu_state_qm/<model_id>/`.

1. Probe GPU4PySCF, the CUDA runtime, free VRAM, atom count, and AO count.
2. Skip the GPU when the conservative calibrated memory estimate plus the
   configured headroom exceeds free VRAM.
3. Save geometry and AO-density checkpoints during GPU optimization.
4. On a GPU import, CUDA, OOM, or calculation failure, start PySCF CPU from
   the latest valid GPU geometry.
5. On a rerun, reuse a completed model. Resume an interrupted GPU attempt from
   its checkpoint, but do not repeat an explicitly failed GPU attempt in auto
   mode.

Fallback is never silent. `cu_state_qm_execution_audit.json` reports the
requested backend, tool resolution, every attempt, fallback reason, elapsed
time, and final backend for every model.

## Validation

The production worker completed B3LYP Opt/Freq/ESP/RESP for water on both
GPU4PySCF and PySCF CPU. A real 21-atom CrossParGen CU model completed on GPU in
53.36 s with no imaginary frequency. Against the established ORCA result:

| Comparison | RMSE (e) | MAE (e) | Maximum absolute difference (e) |
|---|---:|---:|---:|
| Raw RESP | 0.001521 | 0.000954 | 0.004617 |
| After CrossParGen constraints | 0.001449 | 0.000953 | 0.003444 |

The constrained-charge correlation was 0.999979. This validates backend
equivalence for the tested model; it does not remove the per-model frequency,
charge-residual, or parameter-completeness gates.

## Expert controls

```text
--qm-backend auto|gpu4pyscf|pyscf|orca
--qm-python PATH
--xtb PATH|none
--qm-memory-mb INTEGER
--gpu-headroom-mb INTEGER
--resp-nprocs INTEGER
```

The ORCA route is retained for reproduction. Multiwfn is not used.
