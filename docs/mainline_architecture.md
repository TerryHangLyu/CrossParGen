# Mainline Architecture

## Mainline Meaning

`crosspargen_20260718/` is the new trunk of the codebase.  The older dated
folders are regression references.  They should be inspected, copied from in
small pieces, and used as evidence, but not expanded as production code.

The preferred English term for `主干` in this project is **mainline workflow**.
`Core pipeline` is also acceptable when describing the internal execution path.

## Modules To Extract

| Mainline module | Reference source | Current role |
| --- | --- | --- |
| `input` | `For_inputting_chemical_formula/`, `chem_input_rules_20260715/`, `pe_foyer_crosslink_20260717/` | Chemical input normalization and residue-state planning |
| `residue` | `chem_input_rules_20260715/`, `ps_dvb_crosslink_20260713/` | capped models, charge constraints, RTP charge writing |
| `typing` | `pe_foyer_crosslink_20260717/`, Foyer/OPLS-AA | atom typing from oligomer environment |
| `replacement` | `ps_dvb_crosslink_20260713/`, `regression_20260702_generalized_20260713/`, `20260702/` | replace selected polymer fragments with reacted product fragments |
| `topology` | `ps_dvb_crosslink_20260713/`, `regression_20260702_generalized_20260713/`, `pe_cc_smoke/` | specbond generation, pdb2gmx execution, topology checks |
| `cleanup` | `xlink50_pushout_intermol_20260711/`, `pe_cc_smoke/` | QC-driven ring push, LAMMPS soft, GROMACS EM, retry |
| `audit` | all successful dated workflows | JSON/CSV evidence records |

The validated cleanup compatibility runtime is now shipped inside the source
distribution as `pe_cc_smoke/`. This name records provenance; it no longer
means that a separate sibling directory must exist. Production entry points
resolve it through `crosspargen.cleanup_runtime`, and installation doctor
profiles reject an incomplete bundle.

The mature xy-only candidate generator used by the two-dimensional
crosslink-site selector is likewise distributed as
`crosspargen/pinned_v5_selector.py`. `crosspargen.selector_runtime` verifies
its pinned SHA256 before selection, so production builds do not read the old
sibling `Algorithms_for_building_2D_membrane/` development tree.

## Current Mainline Execution Path

Chemical input normalization is now executable through
`crosspargen.chemical_input` and the `chem-input` CLI command.  The first
ported target is the PE smoke-test interface from
`pe_foyer_crosslink_20260717/`:

```text
--CRU "[*]CC[*]" or --CRU "[*:1]CC[*:2]"
-> normalize to "[*:1]CC[*:2]"
-> infer PE_HEAD / PE_REPEAT / PE_TAIL
-> build PE_HEAD-PE_REPEAT-PE_TAIL atom-typing oligomer
-> write provenance, graph, mol2, and JSON audit files
-> optionally run Foyer atom typing and write residue_atom_types.csv
```

Port semantics for two-port CRU inputs:

```text
[*:1] = previous/head-side polymerization port
[*:2] = next/tail-side polymerization port
```

For the PE direct C-C crosslink replacement fragment, the accepted four-port
input is:

```text
[*:2]CC([*:1])C([*:3])C[*:4]
```

Fragment port semantics:

```text
1 = chain A previous residue
2 = chain A next residue
3 = chain B previous residue
4 = chain B next residue
```

Foyer typing is available through `--run-foyer`.  The current PE run detects the
installed Foyer OPLS-AA XML and assigns:

```text
PE_HEAD   C1 = opls_135, C2 = opls_136
PE_REPEAT C1 = opls_136, C2 = opls_136
PE_TAIL   C1 = opls_136, C2 = opls_135
```

The Foyer output is stored as an audit and atom-type table.  It does not by
itself make a complete production force-field package; RESP charges, bonded
parameter completeness, `.rtp`, `.hdb`, `specbond.dat`, and `pdb2gmx` checks
remain separate workflow stages.

The `goal_20260723_0` PE aromatic-crosslink input package is now executable
through `pe-aromatic-input`:

```text
normal_repeat_residue = [*]CC[*]
branching_residue = [*]C[*]C[*]
crosslinker = [*]c1ccc([*])ccc1
normal_repeat_residue_charge = 0
starting_cap = H
resp_cap = CH3
ending_cap = H
crosslinker_charge = 0
```

Current behavior:

```text
-> normalize [*]CC[*] to [*:1]CC[*:2]
-> recognize [*]C[*]C[*] as [*:1]C([*:2])C[*:3]
-> validate the aromatic crosslinker with RDKit
-> reject the raw [*]c1ccc([*])ccc1 string unless the audited suggested
   para-phenylene form is explicitly enabled
-> generate ordinary HEAD-REPEAT-TAIL atom-typing model
-> generate residue-level crosslinked atom-typing model
-> generate RESP charge/equivalence constraints
-> generate four RESP/QM XYZ and ORCA input templates under resp_models/
```

The corrected para-phenylene form currently used for continued planning is:

```text
[*:1]c1ccc([*:2])cc1
```

The ordinary PE Foyer typing succeeds with the installed Foyer OPLS-AA XML.
The crosslinked local model currently exposes a real force-field coverage gap:
the standard Foyer OPLS-AA XML fails to type the benzylic/branching carbon that
is bonded to the PE backbone, another branch carbon, one hydrogen, and the
aromatic crosslinker.  This is recorded in
`crosslinked_foyer_typing_audit.json` when `--run-foyer` is requested.  The next
mainline stage must decide whether to add a reviewed local Foyer override,
derive the type from the 10Q5/OPLS-AA data, or require a user-provided atom-type
override for this environment.

The current package writes `atom_type_override_candidates.json/.csv` as a
review scaffold.  The most important current candidate is:

```text
branching benzylic CH bonded to two aliphatic carbons, one aromatic carbon, and H
-> primary candidate: opls_515
-> basis: 10Q5 labels opls_515 as all-atom C: CH, isopropyl benzene
-> secondary candidate: opls_137
-> status: review_required_before_rtp_generation
```

This is not yet accepted as a production atom type.  It is an auditable next
input for a reviewed local Foyer override or a 10Q5-derived atom-type mapping.

The PS-DVB reproduction path is now executable through
`crosspargen.reproduce.reproduce_ps_dvb`:

```text
fragment replacement
-> pdb2gmx/specbond check
-> PDV rigidfit with run-local insertion map
-> pre-cleanup direct GROMACS EM
-> bond-parameter relief1
-> GROMACS EM
-> bond-parameter relief2
-> strict cleanup wrapper
-> final GROMACS L-BFGS EM
-> final bond and piercing QC
```

The pre-cleanup relief stage reproduces the successful `spacing4_relief2.gro`
logic from the PS-DVB reference branch and writes
`ps_dvb_precleanup_relax_audit.json`.  In the current passing mainline run, this
stage produces a clean enough start structure for final EM, so the cleanup
wrapper accepts with zero LAMMPS rounds.

The 20260702 regression path is also executable through
`crosspargen.reproduce.reproduce_20260702` using the generalized regression
wrapper:

```text
copy dry source inputs
-> rebuild dry main-chain PDB
-> fragment replacement with xlink_full_pipeline.py
-> pdb2gmx/specbond check
-> strict cleanup loop
-> final GROMACS L-BFGS EM
-> final bond and piercing QC
```

The passing mainline run uses `quota_trials=1` and single-rank conda LAMMPS
(`--lammps-np 1`).  A multi-rank conda LAMMPS probe failed because the runtime
PMI/PMIx environment did not match the conda MPI stack.  The historical
`quota_trials=80` selector path remains a performance/refactoring target.

## First Regression Targets

### PS-DVB

Evidence currently comes from:

- `../ps_dvb_crosslink_20260713/ps_dvb_spacing4_success_audit_20260714.md`
- `../ps_dvb_crosslink_20260713/ps_dvb_spacing4_emtol100_localrunner_cleanup_audit.json`
- `runs/reproduce/ps_dvb_preclean_relief_probe/reproduce_ps_dvb_audit.json`

Required final criteria:

- 120 p-DVB crosslinkers inserted
- 240 selected styrene repeat sites
- same-chain crosslinks = 0
- special-bond missing count = 0
- crosslinked fragment net charge = 0
- `missing_params=0`
- `bond_fail_count=0`
- `piercing_count=0`
- `Fmax < 500`

### 20260702 Regression

Evidence currently comes from:

- `../regression_20260702_generalized_20260713/regression_success_audit.md`
- `../regression_20260702_generalized_20260713/sample_01/regression_run_summary.json`
- `runs/reproduce/regression_20260702_quota1_with_cleanup_np1/reproduce_20260702_audit.json`

Required final criteria:

- starts from `../20260702/dry_membrane_candidate_source/`
- 120 `2C5` crosslinking fragments inserted
- crosslinked fragment net charge = +2
- special-bond missing count = 0
- `missing_params=0`
- `bond_fail_count=0`
- `piercing_count=0`
- `Fmax < 500`
