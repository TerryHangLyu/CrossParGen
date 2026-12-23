# BOSS Direct carbonyl LJ sources

The `boss-direct` backend (`--force-field-backend boss-direct`) asks
`typeQLJ` for a no-QM result and runs BOSS in classical single-point mode
(`711`). On BOSS 5.1, the no-QM `typeQLJ`
path can still return `C` with generic LJ (3.550 A, 0.070 kcal/mol). A
classical single point verifies what is in its input; using `711` alone
does not replace that generic input with a contextual atom type.

For the supported neutral subgraphs, CrossParGen now checks the active
atom-type record in the user's authorized `oplsaa.par` before assembling
the typed Z-matrix:

| Supported carbonyl environment | BOSS type | Local reference examples |
| --- | ---: | --- |
| Alkyl carboxamide, with conventional singly acylated nitrogen | 235 | Acetamide, N-methylacetamide, N,N-dimethylacetamide |
| Unsubstituted urea | 247 | Urea |
| Acyclic dialkyl ketone | 280 | Acetone, 2-butanone |

The three verified records have the same LJ: 3.750 A, 0.105 kcal/mol
(0.375 nm, 0.43932 kJ/mol). For a matching graph, a known generic `C` row is
replaced; an already-correct row is retained. An unexpected typeQLJ value,
missing or conflicting numeric database record, or a disagreement with
native MM output stops the calculation. The carbonyl retains the `C`
bonded class. Its local Z-matrix type has a zero charge placeholder;
CrossParGen does not inherit the database charge. The final atom charges
remain independent, explicitly attributed RESP values.

The resolution and parameterization audits retain the source atom index,
typeQLJ row, contextual numeric type, parameter-file SHA-256 and line,
local Z-matrix type, and the GROMACS LJ after native MM verification. The
classical parser rejects BOSS QM output even when its early OPLS table
matches the input: the BOSS 5.1 AM1/CM1A `sum` can write a different LJ
table in its final Z-matrix. Historical chemistry packages are not
rewritten by this change.

## Protection against later LJ replacement

The native `boss-direct` workflow checks **every real atom**, not just
the carbonyls listed here. It compares the resolved typeQLJ assignments
with the custom type IDs and LJ values in the actual input (`optzmat`)
and final Z-matrix (`sum`), and with the class/LJ values reported for
each atom in the classical `out` table. The comparison uses the native
units and the precision written into the resolved assignments. Partial
or ambiguous tables, QM/CM1A output, or any change in an assignment stop
parameter export with `boss_classical_lj_roundtrip_audit.json`. The
manifest records the pass and the three file hashes. Zero LJ on a
permitted hydrogen and the independent RESP charges are not changed.

An unchanged assignment is not evidence that the original atom type was
chemically correct; that requires separate reference data for the local
environment. This check does not certify parameters from the separate
LigParGen backend or legacy packages.

This is not a general carbonyl rule. It does not change ester, carbamate,
aldehyde, substituted urea, or imide typing; any existing imide-specific
policy remains separate. It does not validate torsions, the LigParGen
backend, or transfer free energies. When using the same solute state in
two solvents, use the same solute parameters and separately audit each
system's nonbonded defaults and overrides.

Unit tests use synthetic records. For an optional native integration test:

```bash
export BOSSdir=/path/to/authorized/boss
CROSSPARGEN_RUN_BOSS_CARBONYL_INTEGRATION=1 \
  python -m pytest -q tests/test_boss_carbonyl_lj.py tests/test_boss_lj_roundtrip.py
```
