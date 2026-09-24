# Direct BOSS 5.1 Backend Implementation

- Date: 2026-09-16
- Implementation tree: `crosspargen_20260914`
- Status: experimental, fail-closed

## 1. Result

CrossParGen now has a `boss-direct` force-field backend that calls a user-installed
BOSS 5.1 toolchain without importing LigParGen, invoking the LigParGen CLI, or
using LigParGen's Python parsers/exporters.

```text
CrossParGen molecular graph
-> BOSS autozmat
-> typeQLJ (QM charges? N)
-> local typed ZMAT with zero charge placeholders
-> BOSS 5.1 mode 711 / FULLM
-> strict OPLS parameter and source-record audit
-> CrossParGen constrained RESP replacement
-> explicit numerical RTP / GROMACS force-field package
```

The route was rerun successfully for one connected `C80H162` molecule with
242 atoms. It obtained 242 atom/LJ assignments, 241 bonds, 480 angles and 711
proper torsions without AM1, CM1A or LigParGen. This proves that the LigParGen
200-atom boundary is not a universal limit of this BOSS classical path. It
does not establish a universal BOSS size or chemistry limit.

## 2. Responsibility Boundary

| Responsibility | Owner |
|---|---|
| Polymer, CU/state and reacted-product graph construction | existing CrossParGen chemistry layer |
| Local chemical-environment extraction | existing CrossParGen academic-OPLS projection layer |
| Structure to generic ZMAT | BOSS-distributed `autozmat`, orchestrated by `BossBackend` |
| OPLS class and LJ assignment | BOSS-distributed `typeQLJ` with charge generation disabled |
| Local ZMAT type IDs | `BossBackend`; IDs represent local class/LJ signatures, not canonical `opls_xxx` IDs |
| Bond, angle and torsion expansion/lookup | BOSS 5.1 mode 711 with `FULLM` |
| Proper/improper graph classification | CrossParGen, checked against molecular connectivity |
| Parameter parsing, source tracing and OPLS-to-GROMACS conversion | `BossBackend` |
| RESP QM calculation and constrained fitting | existing CrossParGen RESP workflow |
| RTP, force-field and specbond construction | existing CrossParGen residue/export layer |
| Membrane construction and cleanup | existing dry2d workflow |

LigParGen remains an optional development reference and regression oracle. It
is not on the `boss-direct` runtime path.

## 3. External Dependency Contract

BOSS is not redistributed with CrossParGen. The user must install BOSS 5.1 legally
and either set `BOSSdir` or pass `--bossdir`.

`BossToolchain.discover()` requires and hashes:

```text
$BOSSdir/BOSS
$BOSSdir/autozmat
$BOSSdir/miscexec/typeQLJ
$BOSSdir/oplsaa.par
$BOSSdir/oplsaa.sb
$BOSSdir/scripts/OPLMpar
$BOSSdir/00README.txt
```

`BOSS`, `autozmat` and `typeQLJ` must be executable. The local README must
identify version 5.1. Missing files, wrong version or a non-executable program
stop before parameterization.

## 4. Implementation Files

| File | Purpose |
|---|---|
| `crosspargen/boss_backend.py` | toolchain discovery, execution, mapping, parsing, source tracing, conversion and strict gates |
| `crosspargen/academic_opls_parameterization.py` | common fragment adapter; keeps all LigParGen imports inside the legacy branch |
| `crosspargen/ligpargen_full.py` | reused backend-neutral overlap consensus, CU-state projection and explicit numerical RTP writer |
| `crosspargen/cli.py` | `--force-field-backend boss-direct`, `--bossdir`, `--boss-max-atoms`, automatic RESP integration and standalone resume command |
| `crosspargen/capabilities.py` | versioned experimental backend capability |
| `crosspargen/cli_architecture.py` | architecture/backend validation |
| `crosspargen/dry2d_integrated.py` | recognizes `BOSS_DIRECT.ff` as a generated package |
| `tests/test_boss_backend.py` | conversion, mapping, >200-atom, improper, source and charge-gate tests |
| `experiments/direct_boss/run_backend_regressions.py` | real BOSS chemical-domain regression runner |
| `experiments/direct_boss/compare_pvp_ligpargen_reference.py` | PVP direct-vs-LigParGen parameter multiset comparison |

The shared module/file names containing `ligpargen_full` are retained for
backward compatibility. In the direct branch their parameter provider is
`BossBackend`; generated outputs are under `boss_direct_full/` and
`generated_forcefield/BOSS_DIRECT.ff`.

## 5. Invocation

End-to-end chemistry input uses the existing automatic workflow:

```bash
export BOSSdir=/path/to/boss

crosspargen copolymer-input \
  --name EXAMPLE \
  --CRU '[*]CC[*]' \
  --CU-charge 0 \
  --starting-cap H \
  --resp-cap '[C[*]]' \
  --ending-cap H \
  --force-field-backend boss-direct \
  --ligpargen-charge-source resp \
  --auto-resp \
  --out-dir runs/example_boss_direct
```

Despite the compatibility option name, `--ligpargen-charge-source resp` means
that the academic-OPLS package uses CrossParGen RESP charges. `boss-direct` rejects
CM1A and CM1A-LBCC selections.

For an existing chemistry package:

```bash
crosspargen copolymer-boss-direct-package \
  --package-dir runs/example_boss_direct \
  --bossdir "$BOSSdir"
```

This standalone command may create a parameter package with temporary zero
charges, but it is not production-ready until an executed, accepted CrossParGen RESP
audit is present and projected.

## 6. Actual BOSS Command Chain

For every connected explicit-H local model, `BossBackend.parameterize()`:

1. Writes an MDL V2000 file with canonical heavy-atom ordering, parent-grouped
   hydrogens, fixed-column parsing, ascending bond endpoints and
   lexicographically sorted bond records. This avoids order-sensitive crashes
   in the legacy `autozmat` reader, including for three-digit atom indices.
2. Runs `autozmat -i mdl -o boss ...` to generate `ZMAT.untyped`.
3. Removes coordinate-only variable torsions that are not graph-valid 1-2-3-4 paths.
4. Converts the ZMAT to `zmat_order.pdb` and establishes the atom map.
5. Runs `typeQLJ` noninteractively with stdin `zmat_order.pdb` followed by `N`.
6. Requires one contiguous class/LJ row per real atom and zero temporary charges.
7. Injects audited graph-star improper topology using BOSS records 160, 161 or 162 where applicable.
8. Assigns local IDs 9500-9999 by `(atomic number, class, sigma, epsilon)` signature.
9. Builds a parameter stream from `OPLMpar` and `oplsaa.par`, with a finite 12 A cutoff by default.
10. Runs `BOSS 711 000000 0.000 0.000 0.000` with `FULLM` and `BANGPAR=oplsaa.sb`.
11. Parses and validates all parameter families and diagnostic output.

Every command, stdin, stdout, stderr and return code is retained in the model
work directory. `autozmat` receives the short relative name `input.mol`, because
long absolute paths can overrun its legacy fixed-width path handling. A retry
recreates only the backend-owned `direct_boss/` subdirectory so stale or empty
ZMAT files cannot contaminate the next attempt.

## 7. Atom Mapping

The backend does not map by atom name. It builds the heavy-atom graphs from
the source RDKit molecule and `zmat_order.pdb`, enumerates element/degree/H-count
preserving graph isomorphisms, and uses pair-distance RMSD plus deterministic
tie-breaking for graph-equivalent alternatives. Attached hydrogens are then
mapped per heavy atom. The final graph and all bonds must match exactly.

`atom_mapping.csv` records:

```text
xpoly_atom_id
boss_zmat_id
boss_output_id
gromacs_atom_id
element
```

The audit also records candidate count, truncation status and mapping RMSD.

## 8. Parameter and Topology Gates

The source molecular graph independently enumerates expected bonds, angles,
proper paths, graph-distance-three 1-4 pairs and supported graph-star
impropers. Observed BOSS terms must cover the expected sets exactly.

Output scanning treats the following as blocking, including when BOSS returns
zero:

```text
No Synonym Found
Using Estimate
missing / unknown / unassigned
failed / fatal / error
NBAT Array Overflow
```

BOSS `Potential Problems` notices caused by explicit graph-star impropers are
accepted only when the reported count and each non-sequential quartet exactly
match CrossParGen's injected improper topology. Other patterns fail.

Every bond and angle is traced to a class-and-value record in the supplied
`oplsaa.sb`. Every proper/improper is traced by selected interaction type,
classes/wildcards and coefficients to `oplsaa.par`. BOSS's three-decimal output
is compared with a 0.000501 tolerance to permit only print rounding. Multiple
matching records are retained in provenance. A value that cannot be traced to
a chemically matching record is rejected.

## 9. Improper Policy

The direct route does not import LigParGen's improper code. CrossParGen explicitly
enumerates three-coordinate centers and currently supports only these locally
validated BOSS families:

| Center/class condition | BOSS record | Meaning |
|---|---:|---|
| carbonyl-like class `C` with an O neighbor | 160 | `O-C-X-Y` |
| class `N` | 161 | `Z-N-X-Y` |
| aromatic carbon class `CA` | 162 | `Z-CA-X-Y` |

The records and database hashes are validated before injection. Other
three-coordinate classes, including the tested pyridinium `NS`, fail closed.
Only the audited pure-`V2` form is converted to a GROMACS periodic improper.

## 10. OPLS to GROMACS Conversion

The emitted package uses:

```text
nbfunc = 1
comb-rule = 3
gen-pairs = yes
fudgeLJ = 0.5
fudgeQQ = 0.5
nrexcl = 3
```

Conversions are:

```text
sigma: A / 10 -> nm
epsilon: kcal/mol * 4.184 -> kJ/mol
bond r0: A / 10 -> nm
bond k: kcal mol-1 A-2 * 836.8 -> kJ mol-1 nm-2
angle k: kcal mol-1 rad-2 * 8.368 -> kJ mol-1 rad-2
```

OPLS Fourier `V1..V4` is converted to Ryckaert-Bellemans `C0..C5` using the
validated OPLS/GROMACS convention. Pure-`V2` BOSS impropers become GROMACS
function 4 with phase 180 degrees, multiplicity 2 and
`k = V2 * 4.184 / 2`.

Bonded terms are stored as explicit numerical RTP interactions, including
cross-residue references. `ffbonded.itp` contains no stock/global lookup rows,
and `pdb2gmx` is not asked to regenerate all proper torsions. This prevents a
coarse class tuple from silently selecting a parameter from another context.

## 11. RESP Integration

`typeQLJ` charge generation is explicitly disabled. Its zero charges are
tagged as placeholders, not as physical charges. Direct parameterization alone
sets `production_ready=false`.

The existing CU/state RESP workflow supplies a charge table with explicit QM
provenance. Projection requires:

* exactly one charge per retained RTP atom;
* accepted executed RESP audit, not a compatibility table;
* declared integer charge closure per ordinary state;
* coupled `2*q(branch)+q(XLINK)` closure for reacted products;
* exact closure after GROMACS decimal serialization.

The gate uses charge provenance, not `charge != 0`, because a valid RESP atom
charge may itself be zero. RESP projection edits only RTP charge fields; atom
types, LJ and bonded parameters are retained.

## 12. Regression Evidence

### C80H162 size regression

Evidence from the final reproducible domain run:
`experiments/direct_boss/backend_regressions_20260916_v10/gt200_n_octacontane/`

| Quantity | Result |
|---|---:|
| Atoms typed | 242 / 242 |
| Bonds | 241 / 241 |
| Angles | 480 / 480 |
| Proper torsions | 711 / 711 |
| Impropers | 0, not applicable |
| 1-4 pairs | 711 |

### PVP trimer control

Direct evidence:
`experiments/direct_boss/backend_regressions_20260916_v10/pvp_h_capped_trimer/`

Frozen LigParGen+BOSS 5.1 reference:
`experiments/direct_boss/references/pvp_trimer_ligpargen_boss51/`

Comparison audit:
`experiments/direct_boss/backend_regressions_20260916_v10/pvp_ligpargen_reference_comparison.json`

| Family | Direct | Reference | Result |
|---|---:|---:|---|
| Atom class/LJ | 53 | 53 | exact multiset match |
| Bonds | 55 | 55 | exact multiset match |
| Angles | 108 | 108 | exact multiset match |
| Propers | 165 | 165 | exact multiset match |
| Impropers | 6 | 6 | exact multiset match |

The comparison intentionally ignores molecule-local type IDs, atom names and
reversible interaction direction.

### Crosslinked package smoke test

The generalized crosslinked path was exercised with a two-ended alkane branch
and linker model at:

`experiments/direct_boss/cli_crosslinked_smoke_20260916/package/`

It generated `generated_forcefield/BOSS_DIRECT.ff` with five residue states,
31 projected atoms, 194 explicit RTP interactions, 49 exact special-bond
interactions and two `specbond.dat` rules. The source-isolation gate confirms
that neither the LigParGen executable nor its Python package was consumed.
This standalone parameter test correctly remains `production_ready=false`
until accepted CrossParGen RESP charges replace the audited zero placeholders.

### Chemical-domain regression

The 2026-09-16 strict run accepted eight cases:

* n-decane;
* n-octacontane (`C80H162`, 242 atoms);
* 2-methoxyethanol;
* N-methylacetamide;
* tetramethylurea;
* methyl N-methylcarbamate;
* H-capped PVP trimer;
* benzene with explicit aromatic impropers.

It rejected:

* dimethyl carbonate: BOSS emitted `Using Estimate` for an unsupported term;
* N-butylpyridinium: the aromatic `NS` graph-star term was verified as a
  deliberate type-0 zero-energy term, but BOSS still reports estimated or
  synonym-transferred bond/angle terms that the strict backend rejects;
* ethylbenzene: BOSS emitted type 133 coefficients associated with a duplicate database ID but not the chemically matching `CT-CT-CA-CA` source record. LigParGen+BOSS reproduces this behavior, but strict source tracing correctly rejects it.

These rejections define current unsupported scope; they are not silently
patched or reclassified as success.

## 13. Provenance

Each `parameterization_manifest.json` records UTC time, CrossParGen version and
backend source hash, BOSS version/root, executable and database paths/hashes,
input structure hash, command artifacts, nonbonded cutoff, mapping audit,
improper records, diagnostics, coverage, RESP source and production status.
Each bonded term additionally carries its exact source line, raw record and
source-file SHA-256.

## 14. Limits and Status

The local BOSS manual documents several separate structural arrays (including
1000 ZMAT atoms, 950 bonds, 950 angles and 1200 variable/additional
dihedrals), but the exact compiled `typeQLJ` maximum is not established. CrossParGen
therefore makes no universal 1000-atom claim. The measured lower bound is 242
atoms for the tested connected alkane. The local-type namespace supports at
most 500 distinct `(element, class, sigma, epsilon)` signatures, which is not
the same as a 500-atom limit.

The default finite cutoff is 12 A. Values outside `(0, 25]` A or non-finite
values are rejected. This avoids the `NBAT Array Overflow in NBPAIR` observed
with an unnecessary 100 A cutoff.

The backend remains **experimental** because formally charged pyridinium
still requires estimated or synonym-transferred bonded terms, while carbonate
and the duplicate-ID aromatic side-chain case are also not accepted.
New chemical classes require direct-BOSS validation, strict source tracing and
preferably a LigParGen+BOSS numeric control before production use.

## 15. Verification Commands

```bash
PYTHONNOUSERSITE=1 PYTHONPATH=$PWD \
  conda run -n crosspargen-gpu pytest -q

PYTHONNOUSERSITE=1 PYTHONPATH=$PWD \
  conda run -n crosspargen-gpu python \
  experiments/direct_boss/run_backend_regressions.py \
  --bossdir /path/to/boss \
  --out experiments/direct_boss/backend_regressions_LOCAL

PYTHONNOUSERSITE=1 PYTHONPATH=$PWD \
  conda run -n crosspargen-gpu python \
  experiments/direct_boss/compare_pvp_ligpargen_reference.py \
  --reference-dir experiments/direct_boss/references/pvp_trimer_ligpargen_boss51 \
  --direct-parameters experiments/direct_boss/backend_regressions_LOCAL/pvp_h_capped_trimer/structured_opls_parameters.json \
  --out experiments/direct_boss/backend_regressions_LOCAL/pvp_reference_comparison.json
```

The unit/regression suite at this implementation point reports `358 passed`.
