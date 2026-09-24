# Direct BOSS >200-Atom Parameterization Audit

Date: 2026-09-16
Scope: isolated evidence promoted into the experimental `boss-direct` backend
in `crosspargen_20260914`; established production workflows remain unchanged.

## Executive conclusion

**Qualified success.** A single covalently connected n-octacontane molecule,
`C80H162` (242 atoms), was parameterized without invoking LigParGen and without
AM1/CM1A. The working path was:

```text
RDKit structure
-> BOSS-distributed autozmat (connectivity/ZMAT only)
-> BOSS-distributed typeQLJ with "QM charges? N"
-> molecule-local typed ZMAT with zero charge placeholders
-> BOSS 5.1 mode 711 + FULLM
-> complete OPLS nonbonded and bonded parameters
```

The graph-based audit found exactly 242 typed atoms, 241/241 bonds, 480/480
angles and 711/711 proper torsions. The alkane has no chemically required
impropers, and no non-proper dihedral was emitted. No missing, estimated,
synonym, generic-fallback or zero-valued required parameter was found in the
accepted run. See `direct_boss_parameter_audit.json`.

This demonstrates that the LigParGen 200-atom boundary is not a universal BOSS
classical-parameter-assignment limit. It does **not** yet prove equivalent
coverage for arbitrary heteroaromatic, charged, conjugated or improper-bearing
molecules.

The final reproducible implementation run is
`backend_regressions_20260916_v10/`. All 11 domain cases behaved as expected:
eight strictly accepted and three intentionally rejected. The PVP direct-BOSS
parameter multisets exactly match the frozen LigParGen+BOSS 5.1 reference for
atoms/LJ, bonds, angles, propers and impropers. A crosslinked RTP/specbond smoke
test is retained under `cli_crosslinked_smoke_20260916/package/`.

## Executable and source provenance

| Component | Version/evidence | Local path |
|---|---|---|
| BOSS | BOSS 5.1, Linux Version Apr 2024 (`out:9`) | `/path/to/boss/BOSS` |
| BOSS typing utility | distributed `typeQLJ` | `/path/to/boss/miscexec/typeQLJ` |
| BOSS ZMAT utility | atomtyping-disabled `autozmat` | `/path/to/boss/autozmat` |
| BOSS databases | current local copies | `/path/to/boss/oplsaa.par`, `oplsaa.sb` |
| LigParGen control | CLI banner `LigParGen2.1` | `/path/to/ligpargen-environment/bin/ligpargen` |
| LigParGen source | installed Python 3.7 package | `/path/to/ligpargen-environment/lib/python3.7/site-packages/ligpargen/` |

`local_evidence_manifest.json` records SHA-256 hashes for these executables,
databases, the BOSS 5.1 manual and the inspected LigParGen source files.

## Direct answers

### Q1. Was a >200-atom molecule successfully handled?

Yes. `C80H162`, 242 atoms, one connected molecule. Both `typeQLJ` and BOSS
returned code 0, and strict graph coverage passed.

### Q2. Was AM1/CM1A bypassed?

Yes. `typeqlj.stdin` contains `N`; `typeqlj.stdout` records the prompt and
successful output. `boss_classical_fullm.par` uses:

```text
QM method, charge calc & scale, solute charges:
         0.00  0  0  0
```

All temporary charges are 0.0 and are explicitly intended to be replaced by
CrossParGen RESP charges.

### Q3. Were all parameter families obtained?

| Family | Expected | Obtained | Result |
|---|---:|---:|---|
| Atom class + LJ | 242 | 242 | pass |
| Bonds | 241 | 241 | pass |
| Angles | 480 | 480 | pass |
| Proper torsions | 711 | 711 | pass |
| Chemical impropers | 0 | 0 | not applicable, pass |

Atom classes were 80 `CT` and 162 `HC`; LJ values were nonzero for every atom.

### Q4. What is the actual size limit?

The BOSS 5.1 manual states these classical structural-array limits:

- 1000 Z-matrix atoms;
- 1200 variable plus additional dihedrals;
- 950 bonds;
- 950 angles.

It separately states AM1/PM3 limits of 100 non-hydrogen and 150 hydrogen atoms,
and a 100-atom normal-mode limit. The C80 test has 162 hydrogens, so it exceeds
the documented semiempirical H limit while remaining inside the classical
limits.

The exact compiled limit of the standalone `typeQLJ` binary is **not established
from available local evidence**. This experiment proves only a lower bound of
at least 80 non-H, 162 H and 242 total atoms. The current experimental local-type
injector also has its own 500-real-atom limit from reserved IDs 9500-9999; that
is not a BOSS structural limit.

### Q5. Does direct BOSS agree with LigParGen+BOSS for a small control?

Yes. For n-decane (`C10H22`, 32 atoms), numeric multisets were equal for:

- atom class, sigma and epsilon;
- bond equilibrium values and force constants;
- angle equilibrium values and force constants;
- torsion types and four OPLS Fourier coefficients.

Different atom ordering and BOSS `Delta` conformational-search step sizes were
excluded from the force-field comparison because they are not force constants.

### Q6. Can CrossParGen use a direct BOSS + RESP route?

Technically yes, for the validated chemical scope:

```text
CrossParGen connectivity
-> BOSS-compatible ZMAT/PDB ordering
-> typeQLJ(no QM)
-> BOSS 711/FULLM
-> strict parameter-coverage gate
-> RESP charge replacement
-> residue/RTP/GROMACS topology
```

The important qualification is that this is a direct **BOSS installation
toolchain** backend, not a call to the `BOSS` executable alone. The installed
`autozmat` reports `Atomtyping Disabled Version`; `typeQLJ` supplies the OPLS
class/LJ assignment before BOSS expands bonded terms.

### Q7. What must CrossParGen implement?

1. Structure/connectivity normalization and stable atom mapping.
2. BOSS ZMAT creation and graph sanitation.
3. Noninteractive `typeQLJ` wrapper with QM explicitly disabled.
4. Atom-class/LJ parser and molecule-local type writer.
5. BOSS mode-711/FULLM command wrapper with controlled cutoffs.
6. Bond/angle/proper/improper parser and graph-completeness gate.
7. OPLS-to-GROMACS unit and functional-form conversion.
8. RESP charge replacement with exact total-charge constraints.
9. Provenance, duplicate-match and warning audit.

### Q8. Can LigParGen leave the core path?

For the validated direct route, yes: LigParGen is now only a
reference/regression tool. The accepted domain includes alkane, ether/alcohol,
amide, urea, carbamate, PVP and benzene cases. The backend remains experimental
and fails closed for current unsupported cases such as N-butylpyridinium,
dimethyl carbonate and an ethylbenzene duplicate-record torsion. A focused
follow-up established that the pyridinium `NS` graph-star improper is a
deliberate type-0 zero-energy term, not missing type 161; N-butylpyridinium is
still rejected because BOSS estimates or synonym-transfers multiple bond and
angle parameters. See `NS_IMPROPER_VALIDATION.md`. Runtime still
requires a locally installed, usable BOSS toolchain unless
redistribution/licensing is separately resolved.

## Local BOSS limits and behavior

The authoritative local manual is
`/path/to/boss/bossman/boss51.pdf`.
Relevant extracted evidence includes:

- `ICALC=7`: single-point force-field calculation;
- `NEWZMAT=FULL`: expand automatic ZMAT designations;
- missing parameters are flagged in output;
- local types 800-899 and 9500-9999 may carry nonbonded parameters in ZMAT;
- 1-4 Coulomb and LJ terms are divided by scale factors whose defaults are 2.0.

The accepted run invokes:

```text
/path/to/boss/BOSS 711 000000 0.000 0.000 0.000
```

with `PARAMETER=boss_parameter_stream.par`, `BANGPAR=oplsaa.sb`, a 12 A
nonbonded cutoff and `FULLM` in the parameter header.

## What NEWZM and FULLM do in LigParGen

Local LigParGen 2.1 source, `ligpargen/tools/boss.py:133-214`, shows:

1. mode 211 + `NEWZM` + charge generation enabled;
2. mode 711 + `FULLM` + charge generation disabled;
3. mode 211 + `NEWZM` + charge generation enabled;
4. optional optimization iterations.

`generatePARFile` at lines 22-52 emits `0.00 0 0 0` when charge generation is
disabled. `FULLM` expands the internal bonded assignment; `NEWZM` writes an
updated ZMAT and, in the normal LigParGen path, is coupled to the AM1/CM1A
steps. LigParGen itself performs structure preparation, orchestration, output
parsing, improper classification and format conversion; BOSS performs the
force-field lookup/calculation represented in its `out` and `sum` files.

The local source separates responsibilities as follows:

| Responsibility | Actual owner and evidence |
|---|---|
| Input parsing, RDKit structure and initial ZMAT | LigParGen `ligpargen.py:174-189` |
| AM1/CM1A or CM1A-LBCC request | LigParGen writes the request in `tools/boss.py:22-52`; BOSS executes it during mode 211/NEWZM |
| OPLS class and LJ assignment in the direct route | BOSS-distributed `typeQLJ`; its `QM charges? N` branch was used |
| Bond, angle and torsion lookup | BOSS mode 711/FULLM against `oplsaa.sb` and `oplsaa.par` |
| Parsing bonds and angles | LigParGen `topology/Molecule.py:515-639` |
| Parsing torsions and classifying impropers | LigParGen `topology/Molecule.py:641-728`; the central-atom graph test is at lines 703-725 |
| Unit and OPLS-Fourier-to-GROMACS conversion | LigParGen `inout/gromacs.py:88-308` |

Thus LigParGen is not the source of the accepted force constants, but it does
make consequential orchestration, parsing, improper-classification and export
decisions. The direct experiment replaces those LigParGen functions with
small auditable scripts while retaining the BOSS installation's typing utility,
databases and `BOSS` executable.

## Direct path construction

1. `generate_test_molecules.py` makes deterministic C10 and extended C80 MOL/PDB
   structures.
2. `autozmat` converts MOL to a generic ZMAT. The local binary cannot type OPLS;
   its source Makefile selects the no-`libatomtype` build.
3. The ZMAT is converted to PDB in ZMAT atom order.
4. `typeQLJ` is run with answer `N`, yielding class/sigma/epsilon and zero charge
   for all real atoms.
5. `build_typed_zmat.py` injects unique 9500-series local types and nonbonded
   rows.
6. `filter_zmat_variable_torsions.py` removes coordinate-defining quartets that
   are not graph-valid 1-2-3-4 paths and uses one-member ranges such as
   `0008-0008` so BOSS performs MM torsion-type assignment.
7. BOSS 711/FULLM expands and evaluates the complete classical topology.
8. `audit_direct_boss.py` independently enumerates the molecular graph and
   rejects missing, extra, zero or warned assignments.

No LigParGen executable or Python module participates in steps 1-8 for C80.

## Parameter provenance

- Class/LJ: BOSS package `typeQLJ`, QM disabled.
- Bond and angle lookup: current local `oplsaa.sb`.
- Proper torsion lookup: current local `oplsaa.par`.
- Charges: zero placeholders; production route must use RESP.

For the alkane interactions, local database comments identify the selected
bond and angle families as inherited from an earlier parameter source, while
the selected hydrocarbon torsion is explicitly labeled OPLS/2020. Exact local
database records and numerical coefficients are intentionally not
redistributed in this public audit.

Thus only the selected alkane proper torsion can be explicitly classified as an
OPLS/2020 record here. The other selected values are current BOSS 5.1 database
parameters with the provenance comments above; they must not all be called
OPLS/2020.

## Warnings, failures, and ambiguity

### Rejected generic-ZMAT attempt

Passing elemental `C`/`H` directly to BOSS without OPLS typing produced many
`Missing ... Seeking Synonym` and `No Synonym Found - Using Estimate` messages.
This proved that BOSS 711/FULLM does not infer chemical atom classes from bare
elements. That attempt is retained under `runs/n_decane_control/direct_boss/`
and is not counted as success.

### Pair-list overflow at 100 A

An exploratory C80 run with a 100 A nonbonded cutoff ended with
`NBAT Array Overflow in NBPAIR`; evidence is retained at
`runs/n_octacontane_gt200/direct_boss/out`. An extended starting geometry and a
12 A cutoff removed the overflow. This is a fixed pair-list/energy-evaluation
constraint, not a missing force-field parameter, but a backend must set and
audit a finite cutoff.

### Duplicate exact torsion matches

For each `CT-CT-CT-CT` lookup, BOSS reports two exact records and selects type
003. The current database contains:

```text
003  0.850 -0.200 0.200 0.0  CT-CT-CT-CT  hydrocarbon OPLS/2020
004  1.100 -0.200 0.200 0.0  CT-CT-CT-CT  butane OPLS/2020
```

LigParGen+BOSS selects the same type 003. This is deterministic and not a
generic fallback, but it is a real duplicate-exact-match ambiguity that a future
backend should record rather than silently discard.

The `zmat_to_pdb.stderr` message `Atoms may appear as dummies` comes from the
atomtyping-disabled autozmat conversion stage. It is benign here because the
following `typeQLJ` table covers all 242 real atoms and the final BOSS graph
audit is exact.

## LigParGen control and GROMACS fidelity

The accepted n-decane control is in
`runs/reproduction_final_v2/n_decane_control/ligpargen_control/`. Direct BOSS and
LigParGen+BOSS parameter signatures all match.

The audit also transforms BOSS values independently and compares them with the
LigParGen GROMACS ITP:

- sigma: A to nm (`/10`);
- epsilon: kcal/mol to kJ/mol (`*4.184`);
- bond force constants: `*2*4.184*100`;
- angle force constants: `*2*4.184`;
- OPLS Fourier `V1..V4` to GROMACS RB `C0..C5`.

All converted numeric multisets match the ITP. Its defaults are:

```text
nbfunc=1, comb-rule=3, gen-pairs=yes, fudgeLJ=0.5, fudgeQQ=0.5
```

This is consistent with BOSS scale divisors `SCL14L=SCL14C=2.0`.

## Reproduction and evidence map

Run from this directory:

```bash
export BOSSdir=/path/to/boss
./run_experiment.sh
```

Primary accepted evidence:

- `runs/reproduction_final_v2/test_molecule_manifest.json`
- `runs/reproduction_final_v2/n_octacontane_gt200/direct_boss/`
- `runs/reproduction_final_v2/n_decane_control/direct_boss/`
- `runs/reproduction_final_v2/n_decane_control/ligpargen_control/`
- `direct_boss_parameter_audit.json`
- `local_evidence_manifest.json`

The experiment scripts preserve commands, environment, stdin, return codes,
ZMAT, `out`, `sum`, `plt.pdb`, stdout and stderr. The local evidence manifest
records SHA-256 checksums for BOSS, `typeQLJ`, autozmat, both parameter databases,
the manual and the inspected LigParGen source files.

## Recommendation

Proceed with an experimental `BossBackend` only behind a strict capability flag
and provenance gate. First add regression molecules containing aromatic atoms,
heteroatoms, formal charge, conjugation and true impropers. Promote it beyond
experimental status only when each class passes graph completeness and
direct-vs-LigParGen numeric controls. LigParGen should remain the independent
reference during that qualification period.
