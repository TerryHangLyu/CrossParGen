# BOSS 5.1 NS Improper Validation

Date: 2026-09-16

## Conclusion

The pyridinium `NS` center must **not** inherit BOSS improper type 161.
The local LigParGen/BOSS 5.1 reference assigns its three-neighbour graph-star
entry to type 0 with all four Fourier coefficients equal to zero. This is an
inactive term, not a missing parameter. Pyridinium ring planarity is retained
by nonzero proper torsions around `NS-CW` and type-162 out-of-plane terms on
the five aromatic carbon centers.

BOSS type 161 (`Z-N-X-Y`, `V2 = 5.0 kcal/mol`) remains appropriate for planar
class-`N` environments such as amides. It must not be generalized to aromatic
class `NS`, nor to pyramidal three-coordinate `sp3` nitrogen.

## Primary Local Evidence

### BOSS parameter database

`/path/to/boss/oplsaa.par` contains:

- line 5085: type 161, `Z-N-X-Y`, `(V1,V2,V3,V4) = (0,5,0,0)`;
- line 5086: type 162, `Z-CA-X-Y`, `(0,5,0,0)`;
- lines 5349-5353: type-171 proper torsions explicitly involving `NS`, `CW`,
  `CT`, `CS`, `C!` and `HA`, each with `V2 = 5.0 kcal/mol`.

For the OPLS Fourier expression, type 161 has planar minima and a
`5 kcal/mol` barrier at 90 degrees. Applying it to every three-coordinate
nitrogen would therefore incorrectly flatten saturated tertiary amines.

### Existing successful LigParGen/BOSS pyridinium model

Reference directory:

`../crosspargen_20260909/runs/pyridine_bondshell_20260910/system181/package/ligpargen_full/crosslinked_overlapping_fragments/CU0_NORMAL/ordinary_cru_neighborhood_typing_model/radius_4/`

The evidence is internally consistent:

- `xpc_cu0_normal_4.gmx.itp:121` assigns atom `N04` to `opls_804`, whose BOSS
  class is `NS`;
- `xpc_cu0_normal_4.z:603` records the N-centered graph-star entry
  `7 8 9 18 0 0`;
- `out:476` reports the corresponding additional torsion as type 0 with all
  coefficients zero;
- `xpc_cu0_normal_4.gmx.itp:709` consequently emits a zero-strength
  GROMACS improper: `14 15 16 25 4 180.000 0.000 2`;
- the adjacent aromatic carbon graph-star entries use nonzero type 162.

This establishes that the zero `NS` term is deliberate BOSS behavior.

## Direct BOSS Probe

Command:

```bash
env PYTHONPATH=. \
  /path/to/CrossParGen-environment/bin/python \
  experiments/direct_boss/run_ns_improper_probe.py
```

Machine-readable summary:

`experiments/direct_boss/ns_improper_validation_20260916/ns_improper_probe_summary.json`

| Control | Expected improper behavior | Result |
| --- | --- | --- |
| N-butylpyridinium | `NS` graph-star is type 0/inactive; five aromatic carbon type-162 terms remain | Pass |
| Trimethylamine | pyramidal three-coordinate `sp3` N has no forced planar improper | Pass |
| Tetramethylammonium | four-coordinate N is not an improper center | Pass |
| N-methylacetamide | planar class-`N` amide uses active type 161; carbonyl C uses type 160 | Pass |

The N-butylpyridinium run proceeds beyond the previous improper-policy error.
It is still rejected by the strict direct-BOSS gate because BOSS reports 23
blocking missing/synonym/estimated bond and angle findings, including estimated
`CT-NS-CM` and `CT-CT-NS` angles. That is a separate bonded-parameter provenance
problem and does not invalidate the improper result.

## Implemented Policy

`crosspargen/boss_backend.py` now applies a hybridization-aware graph-star
policy:

1. Aromatic pyridinium class `NS`: record type 0 as
   `inactive_zero_energy_improper`; emit no force term.
2. Three-coordinate `sp3` nitrogen: record `nonplanar_sp3_center`; emit no
   planar improper.
3. BOSS class `N` in a planar environment: emit type 161.
4. Carbonyl class `C` with one class-`O` neighbour: emit type 160.
5. Aromatic carbon centers: emit type 162 even when BOSS uses a specialized
   aromatic subclass such as `CM` or `C=`.
6. Any other unvalidated three-coordinate center remains fail-closed.

The audit distinguishes omitted zero/nonplanar terms from missing terms through
`inactive_impropers`; it does not silently discard unknown chemistry.

## Verification

```text
tests/test_boss_backend.py: 15 passed
run_ns_improper_probe.py: improper_policy_validated = true
```

The direct-BOSS backend remains experimental. This validation resolves only the
classification of the pyridinium `NS` improper; it does not approve BOSS's
estimated pyridinium bond/angle parameters for production use.
