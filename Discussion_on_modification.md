# Discussion On Modification

## 2026-07-18 17:05 CST

- Future code changes should be made against the main workflow in
  `xpoly_mainline_20260718/`.
- Old dated folders should remain untouched and should be used as regression
  references only.
- After each round of discussion about modifying the main workflow, append a
  concise note here so the design decisions and requested changes remain
  auditable across Codex sessions.
- Current baseline:
  - PS-DVB full workflow passes through fragment replacement, `pdb2gmx`,
    specbond checking, cleanup, and final QC.
  - 20260702 regression full workflow passes with `quota_trials=1` and
    single-rank conda LAMMPS.
  - Counter anions are included in the 20260702 regression: `2 * n_links = 240`
    `CL` residues for 120 crosslinkers, giving total charge approximately zero.

## 2026-07-18 17:26 CST

- Discussed PE crosslinking with 120 crosslinkers as the next modification case.
- Discussion started from the question: can the workflow figure out the
  starting residue, normal repeating residue, and ending residue based only on
  the input `[*]CC[*]`?
- Answer recorded:
  - The current clean mainline package cannot yet do this natively.
  - The older reference prototype `pe_foyer_crosslink_20260717/` can do it for
    PE and has evidence for `--CRU "[*]CC[*]"`, residue-state planning,
    `PE_HEAD-PE_MIDDLE-PE_TAIL` oligomer generation, and Foyer atom typing.
  - Therefore, this logic should be ported/refactored into the mainline rather
    than reimplemented blindly.
- The current `xpoly_mainline_20260718/xpoly_mainline` package does not yet
  natively infer PE head/repeat/tail residues from a CRU SMILES.  That logic
  exists only as a reference prototype in `pe_foyer_crosslink_20260717/`.
- For PE, the CRU input `[*]CC[*]` is chemically sufficient to infer:
  - `PE_HEAD`: `H-CH2-CH2-[*:2]`
  - `PE_REPEAT`: `[*:1]-CH2-CH2-[*:2]`
  - `PE_TAIL`: `[*:1]-CH2-CH2-H`
- Agreed chemical-input rule:
  - Preferred explicit form: `[*:1]CC[*:2]`
  - Convenience shorthand: `[*]CC[*]`
  - The workflow should normalize shorthand `[*]CC[*]` to `[*:1]CC[*:2]`.
  - Left `[*]` means previous/head-side port `[*:1]`.
  - Right `[*]` means next/tail-side port `[*:2]`.
  - Downstream residue-state planning, oligomer construction, atom provenance,
    RTP writing, and fragment replacement should use the normalized mapped form.
- For asymmetric polymers, explicit mapped ports should be recommended because
  SMILES left/right order is a user-facing convention and should not be trusted
  after canonicalization.
- Process correction: after each future modification discussion round, append
  the note to this file immediately before moving on.

## 2026-07-18 17:40 CST

- User requested incorporating the chemical-formula input methods from
  `pe_foyer_crosslink_20260717/` into the current main workflow
  `xpoly_mainline_20260718/`.
- Implemented a new mainline module:
  `xpoly_mainline/chemical_input.py`.
- New mainline capability:
  - Accept PE CRU input as either explicit `[*:1]CC[*:2]` or shorthand
    `[*]CC[*]`.
  - Normalize shorthand to `[*:1]CC[*:2]` using the rule:
    left `[*]` -> previous/head-side port `[*:1]`; right `[*]` ->
    next/tail-side port `[*:2]`.
  - Infer three PE residue states:
    `PE_HEAD`, `PE_REPEAT`, and `PE_TAIL`.
  - Write `chemical_input_audit.json`, `residue_state_plan.json`,
    `oligomer_atom_provenance.csv`, `oligomer_graph.json`,
    `oligomer_for_atom_typing.mol2`, `oligomer_validation.json`, and
    `chemical_input_package_summary.json`.
  - Parse the PE direct C-C four-port replacement fragment
    `[*:2]CC([*:1])C([*:3])C[*:4]` and record port semantics:
    1 = chain A previous residue, 2 = chain A next residue,
    3 = chain B previous residue, 4 = chain B next residue.
- Added CLI entry point:
  `python -m xpoly_mainline.cli chem-input --name PE --CRU "[*]CC[*]" --crosslink-fragment "[*:2]CC([*:1])C([*:3])C[*:4]" --out-dir runs/chemical_input_pe_shorthand`
- Generated example runs:
  - `runs/chemical_input_pe_shorthand/`
  - `runs/chemical_input_pe_explicit/`
- Updated documentation:
  - `README.md`
  - `docs/mainline_architecture.md`
- Added smoke-test coverage in `tests/run_smoke_tests.py`.
- Verification passed:
  - `python tests/run_smoke_tests.py`
  - `python -m xpoly_mainline.cli audit-native-regressions --out-dir runs/native_regression_audit_after_chem_input`
  - `python -m compileall xpoly_mainline`
- Scope note: this port does not yet perform Foyer atom typing in the mainline.
  It ports the stable chemical-input normalization, residue-state planning,
  oligomer/provenance generation, and four-port fragment input convention.

## 2026-07-18 17:48 CST

- User requested incorporating Foyer atom typing into the current mainline.
- Implemented optional Foyer typing in `xpoly_mainline/chemical_input.py`.
- New behavior:
  - `chem-input` still generates the PE CRU/residue-state/oligomer package.
  - If `--run-foyer` is supplied, the workflow attempts Foyer atom typing on
    `oligomer_for_atom_typing.mol2`.
  - The Foyer stage detects an OPLS-AA Foyer XML automatically, or accepts an
    explicit `--foyer-xml`.
  - The Foyer stage accepts an explicit `--foyer-python` for selecting a Python
    environment containing `foyer`, `parmed`, and `openmm`.
  - A compatibility shim for newer OpenMM / older Foyer behavior was ported
    from `pe_foyer_crosslink_20260717/`.
  - On success, it writes `foyer_typing_audit.json` and
    `residue_atom_types.csv`.
  - On failure, it writes `foyer_typing_audit.json`,
    `foyer_blocker_report.md`, and a placeholder `residue_atom_types.csv`.
- Verified real Foyer typing for PE in:
  `runs/chemical_input_pe_foyer/`.
- Assigned PE carbon atom types:
  - `PE_HEAD C1 = opls_135`
  - `PE_HEAD C2 = opls_136`
  - `PE_REPEAT C1 = opls_136`
  - `PE_REPEAT C2 = opls_136`
  - `PE_TAIL C1 = opls_136`
  - `PE_TAIL C2 = opls_135`
- Updated documentation:
  - `README.md`
  - `docs/mainline_architecture.md`
- Added smoke-test coverage that runs Foyer typing when Foyer is available.
- Verification passed:
  - `python -m xpoly_mainline.cli chem-input --name PE --CRU "[*]CC[*]" --crosslink-fragment "[*:2]CC([*:1])C([*:3])C[*:4]" --run-foyer --out-dir runs/chemical_input_pe_foyer`
  - `python tests/run_smoke_tests.py`
  - `python -m xpoly_mainline.cli audit-native-regressions --out-dir runs/native_regression_audit_after_foyer_input`
  - `python -m compileall xpoly_mainline`
- Scope note: Foyer atom typing is now integrated, but this still does not make
  a complete production force-field package.  RESP charges, bonded parameter
  completeness, `.rtp`, `.hdb`, `specbond.dat`, and `pdb2gmx` checks remain
  separate workflow stages.

## 2026-07-23 PE Aromatic Crosslink Input Correction

- User described a new target based on the current mainline:
  - `normal_repeat_residue = [*]CC[*]`
  - `branching_residue = [*]C[*]C[*]`
  - `crosslinker = [*]c1ccc([*])ccc1`
  - `normal_repeat_residue_charge = 0`
  - `starting_cap = H`
  - `resp_cap = CH3`
  - `ending_cap = H`
  - `crosslinker_charge = 0`
- Important correction from user:
  - The string `starting-normal-ending` means
    `starting_residue-normal_residue-ending_residue`, not merely a capped
    small molecule notation.
  - For atom typing of the crosslinked residue, the structure should be
    residue-level:

```text
starting_residue-branching_residue-ending_residue
                       |
                  crosslinker
                       |
starting_residue-branching_residue-ending_residue
```

- Therefore, the Foyer atom-typing context for crosslinked residues must include
  the neighboring starting and ending residues on both chains, not only
  `H-branching-H` or a directly capped branching fragment.
- The RESP-charge models are separate from the Foyer atom-typing contexts:
  - start RESP model: `starting_cap-normal-resp_cap`
  - normal RESP model: `resp_cap-normal-resp_cap`
  - end RESP model: `resp_cap-normal-ending_cap`
  - crosslink RESP model:

```text
resp_cap-branching-resp_cap
          |
     crosslinker
          |
resp_cap-branching-resp_cap
```

- Charge constraints and equivalent-atom constraints must be explicit and
  auditable.

## 2026-07-23 PE Aromatic Crosslink Goal Restatement

- User asked for a restatement of the intended workflow after clarifying the
  meaning of `starting_residue` and `ending_residue`.
- Current understanding:
  - The workflow should use user-supplied chemical strings and charges:
    `normal_repeat_residue = [*]CC[*]`,
    `branching_residue = [*]C[*]C[*]`,
    `crosslinker = [*]c1ccc([*])ccc1`,
    `normal_repeat_residue_charge = 0`,
    `crosslinker_charge = 0`,
    `starting_cap = H`,
    `ending_cap = H`,
    `resp_cap = CH3`.
  - The normal PE chain residue states are generated from
    `normal_repeat_residue` plus terminal caps:
    `starting_residue`, `normal_residue`, and `ending_residue`.
  - Foyer atom typing for ordinary residues should use the residue-level
    oligomer `starting_residue-normal_residue-ending_residue`.
  - Foyer atom typing for the crosslinked residue should use the residue-level
    two-chain local model:

```text
starting_residue-branching_residue-ending_residue
                       |
                  crosslinker
                       |
starting_residue-branching_residue-ending_residue
```

  - RESP charge models are separate capped models:
    `starting_cap-normal-resp_cap`,
    `resp_cap-normal-resp_cap`,
    `resp_cap-normal-ending_cap`, and the two-branch crosslink model with
    `resp_cap` on all four chain ends.
  - RESP charge fitting must use explicit net-charge constraints and
    equivalent-atom constraints.  The residue-relevant part is constrained to
    `normal_repeat_residue_charge` for normal/start/end residues and to
    `crosslinker_charge` for the non-`resp_cap` part of the crosslinked model.
  - Final model target is 10 PE chains, DP 150, crosslinked by 120 aromatic
    crosslinkers, then processed by the current mainline cleanup/QC workflow.

## 2026-07-23 PE Aromatic Crosslink Goal Prompt

- User wants to run the PE aromatic-crosslink implementation using `/goal`
  mode.
- The prompt should ask Codex to work only in the mainline
  `xpoly_mainline_20260718/`, preserve old dated folders as read-only
  references, and implement the workflow from chemical input through atom
  typing, RESP-model preparation, residue/force-field file generation,
  10-chain DP150 structure generation, 120-crosslink fragment replacement, and
  cleanup/final QC.
- The prompt should make the corrected residue-level Foyer atom-typing context
  explicit:
  `starting_residue-branching_residue-ending_residue` on both chains connected
  by the aromatic crosslinker.

## 2026-07-23 Goal 20260723_0 Created

- User requested a new `/goal` file for the next mainline task.
- Created `goal_20260723_0.md` to capture the PE aromatic-crosslink workflow
  driven by command-line chemical inputs:
  `normal_repeat_residue=[*]CC[*]`,
  `branching_residue=[*]C[*]C[*]`,
  `crosslinker=[*]c1ccc([*])ccc1`,
  `normal_repeat_residue_charge=0`,
  `crosslinker_charge=0`,
  `starting_cap=H`,
  `ending_cap=H`, and `resp_cap=CH3`.
- The goal preserves the corrected distinction between residue-level Foyer
  atom-typing contexts and capped RESP charge models.
- The goal requires validation of mapped ports, residue-state generation,
  ordinary and crosslinked Foyer atom typing, RESP charge constraints,
  `.rtp`/force-field generation, 10-chain DP150 PE network construction with
  120 aromatic crosslinkers, and the latest QC-driven cleanup loop.
- Old dated workflows remain reference-only; new implementation and outputs
  should stay under `xpoly_mainline_20260718/`.

## 2026-07-23 PE Aromatic Input Package Implemented

- Added a new mainline CLI stage:
  `python -m xpoly_mainline.cli pe-aromatic-input`.
- New code remains under `xpoly_mainline_20260718/xpoly_mainline/`; generated
  run outputs are under
  `xpoly_mainline_20260718/runs/pe_aromatic_crosslink_20260723_0/`.
- The stage accepts the goal inputs:
  `normal_repeat_residue=[*]CC[*]`,
  `branching_residue=[*]C[*]C[*]`,
  `crosslinker=[*]c1ccc([*])ccc1`,
  `normal_repeat_residue_charge=0`,
  `crosslinker_charge=0`,
  `starting_cap=H`,
  `ending_cap=H`, and `resp_cap=CH3`.
- `[*]CC[*]` is normalized to `[*:1]CC[*:2]`.
- The PE branching shorthand `[*]C[*]C[*]` is recognized as
  `[*:1]C([*:2])C[*:3]`, with port 2 as the crosslinker attachment.
- RDKit validation shows the raw crosslinker string
  `[*]c1ccc([*])ccc1` does not parse as the intended six-membered
  para-phenylene ring.  The workflow does not silently reinterpret it.  It can
  continue only when `--use-suggested-crosslinker` is explicitly used, which
  records the corrected effective form `[*:1]c1ccc([*:2])cc1`.
- The stage now writes ordinary and crosslinked atom-typing model audits, mol2
  files, RESP charge/equivalence constraints, residue charge planning files,
  placeholder RTP/specbond/parameter completeness audits, downstream build/QC
  placeholders, and `run_manifest.json`.
- RESP planning now writes four actual QM model inputs under `resp_models/`:
  `starting_residue_resp`, `normal_residue_resp`, `ending_residue_resp`, and
  `crosslinked_residue_resp`, each with `.xyz`, ORCA `.inp`, and graph JSON.
  The ORCA template is translated from `1R.gjf`:
  `opt freq b3lyp/6-311g(d,p) scrf=(smd,solvent=water)`.
- Foyer results:
  - ordinary PE `HEAD-REPEAT-TAIL` model types successfully;
  - crosslinked local model currently fails in standard Foyer OPLS-AA at the
    benzylic/branch carbon environment, so a reviewed local override, 10Q5
    atom-type mapping, or user-provided atom-type override is a likely next
    requirement.
- Verification passed:
  - `python -m compileall xpoly_mainline`
  - `python tests/run_smoke_tests.py`
  - `python -m xpoly_mainline.cli audit-native-regressions --out-dir runs/native_regression_audit_after_pe_aromatic_resp_templates`

## 2026-07-23 Atom-Type Override Candidate Audit

- Investigated the crosslinked Foyer failure for the PE aromatic local model.
- Standard Foyer OPLS-AA includes `opls_148` and `opls_149` SMARTS definitions
  for toluene/ethylbenzene-like alkyl substituents, but the current branch
  carbon has one H, two aliphatic carbon neighbors, and one aromatic carbon
  neighbor.
- 10Q5 and Foyer nonbonded data contain `opls_515`, labelled in 10Q5 as
  `all-atom C: CH, isopropyl benzene`, which is the closest current candidate
  for `A_BR_C1 / B_BR_C1`.
- Added `atom_type_override_candidates.json` and
  `atom_type_override_candidates.csv` to the `pe-aromatic-input` output.
- Current important candidate:
  - branching benzylic CH: primary `opls_515`, secondary `opls_137`;
  - para-phenylene aromatic C/H: `opls_145` / `opls_146`;
  - ordinary PE C/H remain Foyer-confirmed `opls_135`, `opls_136`, and
    `opls_140`.
- These candidates are explicitly marked review-required and are not treated as
  completed production atom typing.
- Verification passed again:
  - `python -m compileall xpoly_mainline`
  - `python tests/run_smoke_tests.py`
  - `python -m xpoly_mainline.cli audit-native-regressions --out-dir runs/native_regression_audit_after_pe_aromatic_type_candidates`

## 2026-07-23 PE Aromatic Workflow Completion

- The implementation and all new outputs remain inside
  `xpoly_mainline_20260718/`; dated workflows were used only as read-only
  behavior and regression references.
- Foyer atom typing is now complete for both local models:
  - ordinary `starting_residue-normal_residue-ending_residue`: 20/20 atoms;
  - two-chain aromatic crosslinked model: 48/48 atoms.
- The reviewed local Foyer XML overlay defines the missing
  isopropylbenzene-like branch CH environment as `opls_515`.  Its source and
  SMARTS override are recorded in `foyer_forcefield_overlay_audit.json`.
- Four real ORCA 6.1.1 `B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)` jobs
  completed.  Exact equivalent-atom, fragment-net-charge, and model-net-charge
  constraints are imposed by a minimum-L2 projection of the native ORCA RESP
  charges.  Three-decimal residue rounding preserves equivalence and exact
  neutral residue totals.
- Multiwfn 3.8(dev) is installed and its executable/version were probed, but it
  was not used or claimed as the fitting backend in this run.  ORCA 6.1.1
  already produced complete native RESP tables for all four models, and the
  scripted projection applies the exact custom constraints reproducibly.  This
  backend decision and the final constraint residual are recorded in
  `resp_backend_decision_audit.json`.
- Generated residue states are `PEH`, `PE`, `PEU`, `PED`, `PET`, and `PXA`.
  All hydrogens are explicit, so no `.hdb` addition is required.  The generated
  `.rtp`, `specbond.dat`, `residuetypes.dat`, merged atom-type/charge table, and
  parameter reports are retained with audits.
- The target contains 10 PE chains at DP 150 and 120 para-phenylene
  crosslinkers.  Fragment replacement consumes 240 repeat slots and creates
  120 four-port `PXA` residues.  Selection is inter-chain, non-terminal,
  balanced at 24 selected repeat sites per chain, and has minimum site spacing
  6.
- Real `pdb2gmx` validation reported 480 linking operations.  Direct topology
  comparison found all 480 expected `PEU/PED-PXA` bonds, no missing pair, no
  atom-name mismatch, and no unexpected boundary bond.  A subsequent `grompp`
  runtime parameter gate passed with `missing_params=0`.
- Initial geometry was already clean: 10210 bonds checked,
  `bond_fail_count=0`, maximum bond-parameter deviation `0.008427 A`, 120 rings
  checked, and `piercing_count=0`.  The cleanup loop therefore recorded a
  justified skip of push-ring and InterMol/LAMMPS soft rather than running a
  no-op soft stage.
- A final physical-geometry audit exposed poor initial sp3 directions in the
  first coordinate builder even though bond/piercing/Fmax<500 passed.  The
  builder now derives tetrahedral sites from each carbon's heavy-atom
  neighbours.  At branch carbons, the inward tetrahedral site attaches the
  aromatic linker, the other site carries H, and adjacent-chain radius is
  calibrated so the para ring endpoints are 2.80 A apart.  Rebuilt initial
  geometry has `angle_warn=0`, `angle_fail=0`, and maximum angle deviation
  13.14 degrees.
- Ordinary unconstrained 3D GROMACS L-BFGS was still mandatory and was
  tightened to `Fmax<100`.  It used one RTX 4080 SUPER for short-range
  nonbonded work and 8 CPU threads.  LJ-PME with OPLS geometric mixing removed
  the GROMACS L-BFGS cut-off warning without `-maxwarn`.  Final
  `Fmax=97.507835 kJ mol-1 nm-1`; post-EM QC is `missing_params=0`,
  `bond_fail_count=0`, `piercing_count=0`, `angle_warn_count=0`, and
  `angle_fail_count=0`, with maximum angle deviation 5.84 degrees.
- Added formal mainline CLI stages:
  `pe-aromatic-resp`, `pe-aromatic-forcefield`, `pe-aromatic-build`,
  `pe-aromatic-topology`, `pe-aromatic-cleanup`, and
  `pe-aromatic-verify`.

## 2026-07-23 Separate-Crosslinker Special-Bond Design

- A new generalized topology strategy was proposed for polymer backbones whose
  residue boundaries are not safely handled by whole-residue fragment
  replacement, especially when aromatic connectivity spans residue
  boundaries.
- In this strategy the polymer branching residues and the crosslinker remain
  separate residues.  A coordinate-placement script moves each crosslinker
  reactive atom near the selected reactive atom on a branching residue, and
  `specbond.dat` plus `gmx pdb2gmx` creates the inter-residue covalent bonds.
- The ordinary repeat `[*]CC[*]` describes a PE `CH2-CH2` repeat.  The
  branching form `[*]C[*]C[*]`, normalized as
  `[*:1]C([*:2])C[*:3]`, specifies that its first backbone carbon has three
  heavy-atom connections after crosslinking: previous-chain carbon,
  next backbone carbon, and crosslinker.  It must therefore be `CH`, not
  `CH2`.
- Directly adding a special bond to an unchanged ordinary PE residue would
  leave that carbon with two backbone C-C bonds, two C-H bonds, and one new
  crosslink C-C bond.  The resulting five-coordinate carbon is chemically and
  topologically invalid.  For a two-ended para-phenylene crosslinker, one
  displaced backbone H must be removed at each selected PE site.
- The para-phenylene crosslinker must likewise use a post-reaction atom
  inventory.  Its two attachment carbons have external C-C bonds and no
  attachment-site hydrogens; the remaining four aromatic carbons retain their
  hydrogens.
- Preferred implementation order:
  1. Select the two polymer reaction sites.
  2. Change each selected ordinary residue to an explicit branching residue
     state whose atom inventory already omits the displaced H.
  3. Place a separate post-reaction crosslinker residue near the two sites.
  4. Run `pdb2gmx` with audited `specbond.dat` rules.
  5. Verify atom valence, expected special bonds, and parameter completeness.
- Deleting atoms only after `topol.top` is generated is a possible fallback but
  is much more fragile.  It would require synchronized graph deletion and
  reindexing in coordinates, `[ atoms ]`, bonds, pairs, angles, proper and
  improper dihedrals, exclusions, constraints, position restraints, and any
  virtual-site records.  Therefore the mainline should normally encode the
  post-reaction atom inventory in branching/crosslinker residue definitions
  before `pdb2gmx`, while still deriving that inventory from the user-provided
  branching-residue chemistry.

## 2026-07-23 Why the Leaving Atom Should Be Removed Before pdb2gmx

- `pdb2gmx` is treated as a topology compiler for a supplied chemical graph,
  not merely as a command that appends one bond to an otherwise finished
  topology.  It uses residue templates and the final connectivity to construct
  atom inventories, bonded interactions, exclusions, generated pairs,
  hydrogens, and residue-state-dependent terms.
- The selected PE site changes chemically from an ordinary `CH2` carbon to a
  branched `CH` carbon.  This may change not only atom count but also atom type,
  RESP charge, and every bonded term around that carbon.  Those changes should
  be visible while `pdb2gmx` builds the topology.
- Removing only the coordinate H is insufficient if the selected residue still
  uses the ordinary `.rtp`/`.hdb` state, because `pdb2gmx` may reconstruct the
  ordinary hydrogen inventory.  The residue must instead use a post-reaction
  branching state whose `.rtp` omits that H and whose `.hdb`, if present, adds
  only the correct remaining hydrogens.
- Two safe pre-topology implementations are possible:
  1. The preprocessing script explicitly renames each selected repeat to its
     branching residue state and removes its leaving atom before `pdb2gmx`.
  2. A tested `specbond.dat` rule performs a GROMACS-native residue-state
     transition to dedicated post-reaction residue names, analogous to a
     special-bond state change, so the correct `.rtp` definitions are active
     during topology generation.
- Post-topology deletion would have to remove every interaction containing the
  deleted atom, renumber all later atom references, synchronize the coordinate
  file, and ensure that interactions newly required around the crosslink bond
  are still complete.  A syntactically readable topology could otherwise
  remain chemically incomplete or contain stale terms.
- Pre-topology state conversion also provides a simpler audit invariant:
  each selected branching carbon has three heavy-atom neighbours and one H;
  each para-phenylene attachment carbon has two aromatic-ring neighbours, one
  external branching-carbon neighbour, and no H.

## 2026-07-23 Proposed Branching-State RTP Generation

- The branching `.rtp` should be generated from a structured post-reaction
  molecular graph, not by textually deleting an H line from the ordinary
  residue `.rtp`.
- For the current PE example, mapped inputs should be normalized to:

  ```text
  normal repeat: [*:1]CC[*:2]
  branching:     [*:1]C([*:2])C[*:3]
  ```

  Branching port 1 is the previous/head-side chain connection, port 2 is the
  crosslinker connection, and port 3 is the next/tail-side chain connection.
- Atom correspondence between ordinary and branching residues is established
  from atom maps and graph matching.  The new crosslink port changes the first
  backbone carbon from `CH2` to `CH`; the second backbone carbon remains
  `CH2`.  Stable residue-local atom names are assigned from this correspondence
  rather than from transient RDKit indices.
- Foyer atom typing must be performed on the complete local post-reaction
  environment:

  ```text
  start-branch-end
          |
         PHX
          |
  start-branch-end
  ```

  Types are then projected back to the separate branching (`PEB`) and
  para-phenylene crosslinker (`PHX`) residue atoms with atom-level provenance.
  This preserves the aromatic neighbour in the branching-carbon environment.
- RESP fitting should use the same complete capped post-reaction model.
  Equivalent atoms and the total motif charge are constrained before charges
  are partitioned into `PEB_A`, `PHX`, and `PEB_B`.  The default should enforce
  only the validated atom-equivalence classes and the exact total
  `q(PEB_A)+q(PHX)+q(PEB_B)=crosslinker_charge`.  It must not add a separate
  `q(PEB_A)=q(PEB_B)` constraint.  In a chemically symmetric model that equality
  follows from complete atom-level A/B equivalence; in an asymmetric model it
  may be false.  Forcing every separate residue to zero should likewise be an
  optional explicit charge-partition policy, not an unrecorded assumption.
- The generated `[ PEB ]` residue contains the internal branch `CH`, its one H,
  the second backbone `CH2`, and its two H atoms.  Its internal `[ bonds ]`
  include C-C and C-H bonds; chain-continuation bonds use the established
  previous/next residue atom notation.  The PEB-PHX bond is deliberately absent
  from the `.rtp` and is supplied by `specbond.dat`.
- The generated `[ PHX ]` residue contains six aromatic carbons and four
  aromatic hydrogens.  Its two attachment carbons have no H.  Ring bonds and
  any force-field-required aromatic planarity impropers are included in the
  residue definition; its two external PEB bonds are supplied by distinct
  `specbond.dat` rules using stable attachment atom names.
- The current explicit-H mainline should emit the correct post-reaction H atoms
  in coordinates and `.rtp`, with no `.hdb` rule for `PEB` or `PHX`.  If a
  future hydrogen-rebuilding mode is added, it must have dedicated
  post-reaction `.hdb` entries and a regression proving that the displaced H is
  not regenerated.
- Minimum acceptance tests for generated residue files:
  - graph isomorphism between mapped post-reaction SMILES and RTP atom/bond
    inventory;
  - branching carbon has three heavy neighbours and one H after special bonds;
  - each PHX attachment carbon has three carbon neighbours and no H;
  - all Foyer types and RESP charges retain atom provenance;
  - `q(PEB_A)+q(PHX)+q(PEB_B)` equals the requested crosslinked-motif charge
    after three-decimal rounding;
  - a minimal two-chain/two-bond `pdb2gmx` test writes exactly two expected
    PEB-PHX bonds;
  - subsequent `grompp` reports no missing atom, bond, angle, proper, or
    improper parameters.
- The first implementation can exclude terminal branching sites.  Supporting
  terminal crosslinking later would require separate head-branching and
  tail-branching residue states rather than silently reusing the internal
  `PEB` template.

## 2026-07-23 Aromatic Planarity and Cross-Residue Impropers

- Aromatic atom typing, bonds, angles, and ordinary proper dihedrals do not by
  themselves fully define the desired out-of-plane behavior.  Each sp2
  aromatic carbon should have an OPLS-AA planarity improper containing its two
  ring neighbours and its third substituent.
- For a para-phenylene crosslinker `PHX` with ring atoms
  `CA-CB-CC-CD-CE-CF`, attachment atoms `CA` and `CD`, and hydrogens on
  `CB`, `CC`, `CE`, and `CF`, the six logical impropers are:

  ```text
  CA  CC  CB  HB       ; H at CB remains in the ring plane
  CB  CD  CC  HC       ; H at CC remains in the ring plane
  CD  CF  CE  HE       ; H at CE remains in the ring plane
  CE  CA  CF  HF       ; H at CF remains in the ring plane
  CB  CF  CA  PEB_A_C  ; chain-A substituent remains in the ring plane
  CC  CE  CD  PEB_B_C  ; chain-B substituent remains in the ring plane
  ```

  This follows the current 10Q5/OPLS convention in which the central aromatic
  carbon is the third atom in the four-atom line.  The force-field macro is
  `improper_Z_CA_X_Y`, defined as the periodic term
  `180.0 4.60240 2`.
- The first four interactions are entirely inside `PHX` and belong in its
  `.rtp [ impropers ]` block.  The last two require PEB atoms that are connected
  only by `specbond.dat`, so they cannot be represented robustly as
  self-contained PHX `.rtp` entries.
- Official GROMACS 2025 and newer documentation allows a special-bond line to
  carry an optional custom improper:

  ```text
  resA atomA nbondsA resB atomB nbondsB length newresA newresB
       [atomI atomJ atomK atomL]
  ```

  The four optional atoms use `A-atom`/`B-atom` notation and solve the
  cross-residue improper problem natively.
- The available host module is
  `GROMACS/2024.4-foss-2023b-CUDA-12.4.0`.  GROMACS 2024.4 predates this
  feature; its `pdb2gmx` creates special bonds and associated ordinary bonded
  terms but omits custom cross-residue impropers.
- The mainline should therefore be version-aware:
  - GROMACS >= 2025: emit the two cross-residue aromatic impropers directly in
    the two `specbond.dat` entries.
  - GROMACS < 2025: run `pdb2gmx`, parse the resulting topology structurally,
    resolve the audited PEB-PHX atom pairs, and add exactly the two missing
    improper lines per PHX to the relevant `[ dihedrals ]` section using
    `improper_Z_CA_X_Y`.
- This fallback is qualitatively safer than post-topology atom deletion.  It
  adds two explicitly defined interactions without changing atom inventory or
  indices.  It must nevertheless be idempotent, reject ambiguous atom matches,
  prevent duplicates, and retain before/after topology hashes.
- The existing combined-residue `PXA` template already provides useful
  regression evidence: it contains six `improper_Z_CA_X_Y` entries per
  para-phenylene ring, including the two aliphatic substituent atoms, and
  `pdb2gmx` writes these entries into the generated `[ dihedrals ]` section.
- Required audits and tests for the separate-residue implementation:
  - `aromatic_improper_plan.csv/json` records center, ring neighbours,
    substituent, source (`rtp` or `specbond`/fallback), and parameter macro;
  - exactly six unique aromatic impropers per PHX, hence 720 for 120 PHX
    crosslinkers;
  - exactly four internal and two cross-residue impropers per PHX;
  - no missing or duplicate atom tuple and no improper attached to an sp3
    branching center;
  - `grompp` succeeds with no missing parameters;
  - post-EM geometry QC measures ring-plane RMS displacement and the
    out-of-plane displacement of all four aromatic H atoms and both PEB
    substituent carbons;
  - small benzene, toluene, and `PEB-PHX-PEB` regression structures recover
    planarity after an intentionally introduced out-of-plane perturbation.
- Documentation consulted:
  - GROMACS `pdb2gmx` input-files reference, including custom impropers in
    `specbond.dat`;
  - GROMACS 2025 release notes for the custom-special-bond-improper feature;
  - GROMACS issue 5113 documenting the missing cross-residue improper behavior
    in earlier releases.

## 2026-07-23 Portable Post-pdb2gmx Improper Policy

- The user selected the GROMACS-2024-compatible solution as the common path for
  all supported GROMACS versions.
- The workflow will deliberately omit optional custom-improper fields from
  `specbond.dat`, even when a newer GROMACS release supports them.  Therefore
  `pdb2gmx` has one version-independent responsibility: create the audited
  PEB-PHX special bonds.
- The PHX `.rtp` still contains the four fully intramolecular C-H aromatic
  impropers.  After `pdb2gmx`, an xpoly topology augmentation stage adds the
  two cross-residue PEB-PHX aromatic impropers per PHX for every GROMACS
  version.
- Prefer generating a separate auditable include file, for example:

  ```text
  xpoly_crosslink_impropers.itp
  ```

  containing a `[ dihedrals ]` block, then inserting one guarded include at the
  correct location inside the target `[ moleculetype ]` before `[ system ]`.
  This preserves the unmodified `pdb2gmx` topology as an audit artifact and
  keeps generated additions easy to inspect.
- Atom indices must be resolved from parsed topology records and the audited
  crosslink insertion/special-bond maps.  The implementation must not use
  global text substitution or assume that coordinate atom indices survive
  `pdb2gmx`.
- For each PHX attachment center, the algorithm identifies:
  - the central aromatic carbon;
  - its two bonded aromatic ring neighbours;
  - the external PEB carbon from the verified special bond;
  - the correct force-field atom order
    `ring_neighbor_1 ring_neighbor_2 center external_substituent`.
- The augmentation is idempotent.  A second invocation must verify and reuse an
  identical include rather than append duplicate terms.  Conflicting existing
  terms, ambiguous atom matches, multiple possible target molecule types, or
  missing special bonds are hard failures.
- Preserve both topologies and their hashes:
  - raw `pdb2gmx` topology;
  - augmented production topology;
  - generated improper include;
  - machine-readable before/after audit and one row per improper.
- Acceptance remains six unique aromatic impropers per PHX: four from RTP and
  two from the portable augmentation.  For 120 PHX residues this is 720 total,
  with 240 generated cross-residue terms.
- Run `grompp` after augmentation and inspect its preprocessed topology output
  to prove that all 240 generated cross-residue impropers are active.  Geometry
  and planarity QC after ordinary EM remain mandatory.

## 2026-07-23 Aromatic Improper Force-Constant Policy

- Do not tune aromatic planarity strength by visual preference.  Because this
  workflow uses 10Q5/OPLS-AA, the production default is the force field's
  existing aromatic-carbon macro:

  ```text
  #define improper_Z_CA_X_Y  180.0  4.60240  2
  ```

  This corresponds to a periodic-dihedral coefficient of
  `4.60240 kJ mol-1` (`1.10 kcal mol-1`), phase 180 degrees, and multiplicity
  2.
- The GROMACS periodic form is:

  ```text
  V(phi) = k * [1 + cos(n*phi - phi_s)]
  ```

  For this parameter it becomes `2*k*sin(phi)^2` around a planar minimum.
  Its small-displacement harmonic-equivalent curvature is
  `K_eff = 4*k = 18.4096 kJ mol-1 rad-2` when compared with
  `V = 0.5*K_eff*delta^2`.
- Therefore, `4.60240` must not be copied numerically into a harmonic improper
  function.  Periodic and harmonic force constants have different units and
  interpretations.  The mainline should use the existing macro and preserve
  the OPLS functional form.
- The six overlapping impropers around each para-phenylene ring collectively
  enforce planarity; the strength should not be judged from one term in
  isolation.  Increasing the coefficient without parameterization can distort
  coupled angle/torsion behavior and generate unnecessarily large bonded
  forces.
- The default validation set should include benzene, toluene, and
  `PEB-PHX-PEB`:
  - intentionally displace aromatic H/substituent atoms out of plane;
  - run ordinary EM and short 300 K dynamics;
  - measure ring-plane RMS displacement, substituent out-of-plane distances,
    and improper-angle distributions;
  - confirm that the standard coefficient restores and thermally maintains
    the expected planar geometry.
- Only if the OPLS default fails a quantitative validation should a sensitivity
  study be run, for example `0.5x`, `1.0x`, and `2.0x` the standard coefficient.
  A production change would require a documented QM out-of-plane scan or
  vibrational reference and must be stored as a new parameter provenance
  record rather than silently modifying `improper_Z_CA_X_Y`.

## 2026-07-23 Improper Parameters Are Environment-Specific

- There is no universal improper-dihedral force constant.  The current
  10Q5/OPLS-AA `ffbonded.itp` defines several periodic planarity terms, all
  shown here with phase 180 degrees and multiplicity 2:

  ```text
  improper_O_C_X_Y       43.93200 kJ mol-1
  improper_X_NO_ON_NO    43.93200 kJ mol-1
  improper_N2_X_N2_N2    43.93200 kJ mol-1
  improper_Z_N_X_Y        4.18400 kJ mol-1
  improper_Z_CM_X_Y      62.76000 kJ mol-1
  improper_Z_CA_X_Y       4.60240 kJ mol-1
  ```

- These values are not interchangeable.  They represent different central
  chemical environments such as carbonyl-like centers, planar nitrogen,
  strongly conjugated `CM` carbon, and aromatic ring `CA` carbon.
- Some molecule-specific 10Q5 RTP files also contain explicit values such as
  `10.460 kJ mol-1`.  Such entries are local parameterization choices and
  should not replace the generic aromatic macro without matching chemical
  provenance.
- The generator must choose an improper class from the atom-typed local
  environment and force-field provenance, not from element identity alone and
  not by selecting the numerically strongest parameter.
- Constants from different GROMACS improper functional forms are not directly
  comparable.  A periodic coefficient in kJ/mol and a harmonic coefficient in
  kJ/mol/rad2 require conversion near the minimum before their stiffness can be
  compared.
- For the current para-phenylene `opls_145` aromatic carbons, the selected
  production parameter remains `improper_Z_CA_X_Y = 4.60240 kJ mol-1`.

## 2026-07-23 General Aromatic Improper Generation for Polymer Residues

- The user confirmed that aromatic planarity handling must apply to aromatic
  rings inside ordinary polymer residues, not only to separate crosslinkers.
- For:

  ```text
  normal_repeat_residue = [*]C(c1ccccc1)C[*]
  ```

  the phenyl ring and its backbone substituent are part of the same residue.
  If the ring atoms are `P1-P6`, `P1` is attached to backbone atom `C1`, and
  the remaining ring atoms carry `H2-H6`, the generated RTP impropers are:

  ```text
  P2  P6  P1  C1  improper_Z_CA_X_Y
  P1  P3  P2  H2  improper_Z_CA_X_Y
  P2  P4  P3  H3  improper_Z_CA_X_Y
  P3  P5  P4  H4  improper_Z_CA_X_Y
  P4  P6  P5  H5  improper_Z_CA_X_Y
  P5  P1  P6  H6  improper_Z_CA_X_Y
  ```

- The first term keeps the backbone substituent carbon in the phenyl plane;
  the other five keep aromatic hydrogens in that plane.
- All six interactions are internal to the residue and are therefore written
  directly into the `.rtp` definitions for starting, normal, and ending
  residue states as applicable.
- General generator rule:
  1. Detect each force-field-recognized planar aromatic/sp2 center in the
     complete post-reaction graph.
  2. Identify its two in-ring neighbours and third substituent.
  3. Select the improper class from force-field atom typing and provenance.
  4. Emit one consistently ordered improper per center.
  5. Write fully internal interactions into `.rtp`; route interactions
     containing a special-bond external atom through the portable
     post-`pdb2gmx` augmentation.
- Audits must report expected/generated/missing/duplicate improper counts per
  ring and identify whether every term came from RTP or topology augmentation.

## 2026-07-23 Inter-Residue Planarity in Polyamides and Polyesters

- The user confirmed that the generator must identify and parameterize planar
  centers spanning ordinary repeat boundaries, for inputs such as:

  ```text
  [*]NCCCC(=O)[*]
  [*]OCCCC(=O)[*]
  ```

- This is a general complete-oligomer graph problem.  A single isolated CRU
  hides the previous/next atom at each port, so planar-center detection must run
  after constructing at least a head-repeat-tail or three-repeat local graph.
- Ordinary sequential residue boundaries differ from arbitrary crosslinks:
  native RTP `-atom` and `+atom` references can express interactions with the
  previous and next residue.  Portable post-`pdb2gmx` augmentation is needed
  only for non-sequential `specbond.dat` connections.
- For a polyamide-like repeat with local names `N`, `HN`, `C1-C3`, carbonyl
  `C`, and carbonyl `O`, the normal-residue RTP pattern is:

  ```text
  [ bonds ]
  -C  N
   N  HN
   N  C1
   ...
   C3 C
   C  O
   C  +N

  [ impropers ]
  -C  C1  N  HN  improper_Z_N_X_Y
  C3  +N  C  O   improper_O_C_X_Y
  ```

  The first term keeps the amide N and its three substituents planar.  The
  second keeps the carbonyl C, carbonyl O, local alpha carbon, and next-residue
  N planar.  These exact ordering conventions are already used extensively in
  the 10Q5 peptide RTP database.
- The amide `C(=O)-N` linkage also requires the correct cross-residue proper
  torsions controlling cis/trans preference and restricted C-N rotation.
  Improper completeness alone is not sufficient.  Type-based OPLS proper
  torsions may be generated automatically, but their atom-type lookup and
  provenance must be audited explicitly.
- For a polyester-like repeat with local ether/ester oxygen `OS`, alkyl atoms,
  carbonyl `C`, and carbonyl `O`, the carbonyl-center improper spans the next
  residue:

  ```text
  alkyl_C  +OS  C  O  improper_O_C_X_Y
  ```

  The divalent ester single-bond oxygen itself is generally bent and is not
  assigned a three-neighbour planar improper.  Instead, proper torsions around
  `C(=O)-OS` and `OS-alkyl` control ester conformational behavior and must also
  pass parameter lookup.
- Starting and ending residue states require separate graph-derived terms.
  A cap atom replaces `-C` or `+N/+OS`, and the local hydrogen inventory and
  planarity pattern can change; the normal-residue improper must not be copied
  blindly to terminal states.
- General algorithm:
  1. Build the connected local oligomer including caps and repeat boundaries.
  2. Run Foyer atom typing on the complete graph.
  3. Detect typed trigonal-planar centers and enumerate their three actual
     neighbours, including previous/next-residue atoms.
  4. Match each center to a force-field improper class and stable atom order.
  5. Project the interaction into the appropriate RTP using local,
     `-previous`, or `+next` atom references.
  6. Enumerate cross-boundary proper torsions and verify all parameter matches.
  7. Emit expected/generated/missing/ambiguous interaction audits and reject
     incomplete residue templates.

## 2026-07-23 Crosslinked RESP Fragment-Charge Constraint Revision

- The user rejected an unconditional fragment-level constraint
  `q(PEB_A)=q(PEB_B)`, for two reasons:
  1. When the two branching residues are chemically equivalent, atom-level
     RESP equivalence constraints already make corresponding A/B atom charges
     equal, which necessarily makes their fragment sums equal.
  2. Future crosslinks may join chemically different branching residues, where
     equal fragment sums would be unjustified.
- Revised default constraints for a capped crosslinked RESP model:
  - one explicit target charge for the complete retained post-reaction product
    excluding RESP caps;
  - atom-equivalence constraints only for atom pairs/classes proven chemically
    equivalent in the complete model;
  - no implicit equality between fragment charge sums;
  - optional user-provided fragment charge constraints when chemically known.
- For the current symmetric PEB-PHX-PEB case, the audit may report
  `q(PEB_A)=q(PEB_B)` as a derived result, but it must identify the atom-level
  equivalence classes that imply it and must not list it as an independently
  imposed constraint.
- For a future asymmetric `branch_A-linker-branch_B` product, graph
  automorphism/equivalence analysis must not create cross-side equivalence
  classes unless the complete chemical environments are genuinely equivalent.
  Each side can then carry a different fitted fragment sum while the retained
  product still satisfies:

  ```text
  q(branch_A) + q(linker) + q(branch_B) = target_product_charge
  ```

- Three-decimal RTP rounding must preserve explicit total-charge constraints
  and all valid atom-equivalence classes, but must not introduce fragment-sum
  equality as a rounding side effect.
- Charge audits should distinguish:
  - `explicit_constraints`;
  - `atom_equivalence_classes` and their chemical provenance;
  - `derived_fragment_charge_sums`;
  - `user_overrides`;
  - pre/post-rounding residuals.

## 2026-07-23 Existing Total Crosslinked-Product Charge Evidence

- Inspection confirmed that the latest `goal_20260723_0` run already imposes
  the required total retained-product charge constraint.
- In `resp_charge_constraints.json`, the `crosslinked_residue_resp` model
  defines:

  ```text
  charge_constrained_part = complete model excluding four resp_cap groups
  target_net_charge       = 0
  model_total_charge      = 0
  ```

- The RESP projection audit includes separate `fragment_net_charge` and
  `model_net_charge` linear constraints.  Its post-projection maximum absolute
  residual is approximately `4.02e-16 e`; three-decimal rounding preserves an
  exact zero retained-fragment total.
- The same run already imposes atom-level symmetric equivalences such as
  `B1=A1` and `A2=B2`; it does not contain a separately labelled
  `q(PEB_A)=q(PEB_B)` fragment-sum constraint.
- Therefore, the revised design does not need to add or replace the total
  charge equation.  Future work only needs to:
  - retain the existing total retained-product constraint;
  - partition/report derived `branch_A`, linker, and `branch_B` charge sums;
  - avoid adding an unnecessary fragment-equality constraint;
  - support asymmetric equivalence maps and user-specified fragment-charge
    overrides.

## 2026-07-23 Reconfirmed CRU Command-Line Contract

- The existing mainline command accepts both spellings:

  ```text
  --CRU
  --cru
  ```

  through one argparse destination, `args.cru`.
- Preferred two-port constitutional repeating-unit input:

  ```text
  [*:1]...[*:2]
  ```

  with port 1 representing the previous/head-side polymer connection and port
  2 representing the next/tail-side connection.
- Shorthand:

  ```text
  [*]...[*]
  ```

  is normalized deterministically by token order: the first/left port becomes
  `[*:1]` and the second/right port becomes `[*:2]`.
- The CRU graph is used to construct chemically connected starting, normal,
  and ending residue states and a start-repeat-end local oligomer.  Head and
  tail caps default to H, while RESP caps are separate inputs and default to
  CH3.
- The earlier `--crosslink-fragment` input is a separate four-port,
  already-crosslinked product representation.  The newly discussed portable
  strategy will instead keep `--cru` for the ordinary polymer and introduce
  explicit branching-residue and separate-crosslinker inputs.
- Current implementation limitation: `normalize_two_port_cru()` still accepts
  only PE `[*]CC[*]`/`[*:1]CC[*:2]` and explicitly rejects other CRUs.  The
  polystyrene, polyamide, polyester, aromatic-improper, and cross-boundary-term
  rules discussed afterward are design requirements for the next generalized
  parser/generator, not claims that the current PE-only CLI already handles
  them.

## 2026-07-24 Three-CU Copolymer Input and Indexed Branch Replacement

- The proposed CRU is an ordered list of three constitutional-unit SMILES,
  supplied after one `--CRU` option.  Each shell value should be quoted
  independently:

  ```text
  CU[0] = [*]C(c1ccccc1)C[*]
  CU[1] = [*]CC[*]
  CU[2] = [*]C(O)C[*]
  ```

- The originally typed first CU,
  `[*]C(c1cccccc1)C[*]`, contains seven aromatic `c` atoms and fails RDKit
  kekulization.  The six-membered phenyl form
  `[*]C(c1ccccc1)C[*]` parses successfully.  The workflow must reject the
  original input and suggest the corrected form rather than silently changing
  it.
- Each two-port CU is normalized independently to mapped ports:

  ```text
  [*:1]...[*:2]
  ```

  Port 1 is the previous/head-side connection and port 2 is the
  next/tail-side connection.
- Ordered CRU assembly connects:

  ```text
  CU0.port2 -> CU1.port1
  CU1.port2 -> CU2.port1
  ```

  Repeating CRUs connect `CU2.port2` to the next `CU0.port1`, producing
  `...CU0-CU1-CU2-CU0-CU1-CU2...`.
- `--branching_index 2` is explicitly zero-based and selects the third CU type,
  `CU[2]`, as the only CU eligible for replacement by the branching residue.
- The shorthand branching input `[*]C[*]C[*]` is syntactically ambiguous as
  ordinary SMILES and must be normalized by the established special rule to:

  ```text
  [*:1]C([*:2])C[*:3]
  ```

  Branch port 1 reconnects to the preceding CU1, port 3 reconnects to the next
  CRU's CU0, and port 2 attaches to the crosslinker.
- The crosslinker
  `[*]OC(=O)c1ccc(cc1)C(=O)O[*]` parses successfully as a two-port
  para-disubstituted six-membered aromatic bridge.  Its normalized port 1 and
  port 2 terminal oxygens attach to branch port 2 on two selected CU2 sites.
- This post-reaction partition means that ordinary CU2's hydroxyl O/H atoms are
  removed when CU2 is replaced, while the two ester O atoms are supplied by
  the separate crosslinker residue.  The final retained graph contains
  backbone-C-O-C(=O)-aryl-C(=O)-O-C-backbone with valid carbon and oxygen
  valences.
- `--CU_charge 0 0 0` supplies one ordinary-residue net-charge target per CU
  and must have the same length/order as `--CRU`.  Starting and ending residue
  states use H caps; RESP boundary models use CH3 caps.
- `--crosslinker_charge 0` retains its current semantics as the target charge
  of the complete retained two-branch-plus-crosslinker RESP product, excluding
  RESP caps.  No independent equality between the two branch fragment sums is
  added; symmetric atom-level equivalence may make it a derived result.
- Expected residue-state planning includes at minimum:
  - a head state for the first chain CU0;
  - internal CU0, CU1, and ordinary CU2 states;
  - a tail state for the last chain CU2;
  - an internal branched CU2 replacement state;
  - a separate ester-aromatic crosslinker state.
  Terminal branching can remain ineligible initially.
- Bonded-term implications:
  - CU0 phenyl rings require six internal aromatic impropers per residue;
  - the crosslinker requires six aromatic impropers and carbonyl-center
    impropers;
  - the special branch-C-to-ester-O bonds do not create a cross-residue
    aromatic improper, but their cross-residue angles and proper torsions,
    especially branch-C-O-C(=O), must be generated and parameter-audited.
- This input is not supported by the current PE-only `--CRU` implementation.
  Required next changes include list-valued CLI parsing, per-CU normalization
  and charges, ordered CRU graph assembly, zero-based indexed replacement,
  generalized residue-state generation, complete-oligomer Foyer/RESP models,
  and internal/cross-residue bonded-term generation and audits.

## 2026-07-24 Current Atom-Typing Capability Boundary

- The validated PE aromatic workflow already performs real Foyer atom typing
  on complete local chemical environments:
  - ordinary PE head-repeat-tail model: 20/20 atoms typed;
  - symmetric PE-aromatic crosslinked model: 48/48 atoms typed.
- This proves the existing Foyer execution, atom provenance, and assignment
  collection path, but it does not make the chemical-input parser generic.
- The newly specified three-CU copolymer is not yet supported by current code.
  The current `normalize_two_port_cru()` accepts only PE, and no current path
  assembles the nine-residue local oligomer, indexed CU2 branching replacement,
  or ester-aromatic crosslinked product needed for chemically correct typing.
- The generalized atom-typing implementation must:
  1. construct the complete connected multi-CU oligomer before typing;
  2. construct the complete two-branch-plus-crosslinker product before typing;
  3. run Foyer on those complete graphs so types see neighbouring CUs and
     crosslink bonds;
  4. project assignments back to stable CU/residue-local atom names;
  5. reject and audit every untyped or multiply typed atom;
  6. separately generate/audit bonds, angles, proper and improper parameters,
     because atom typing alone does not prove bonded-parameter completeness.
- Therefore the accurate status is: atom typing works for the validated
  PE-specific workflows, while generalized three-CU atom typing is the next
  implementation task and must not be described as already complete.
## 2026-07-24: Three-CU Copolymer Atom Typing Implemented

- The mainline now has a non-overwriting `copolymer-input` command for an
  ordered multi-CU CRU. The exact validated input is:
  - `CU0 = [*]C(c1ccccc1)C[*]`
  - `CU1 = [*]CC[*]`
  - `CU2 = [*]C(O)C[*]`
  - `branching_residue = [*]C[*]C[*]`
  - zero-based `branching_index = 2`
  - `crosslinker = [*]OC(=O)c1ccc(cc1)C(=O)O[*]`
  - `CU_charge = 0 0 0`
  - real head/tail caps `H`, RESP cap `CH3`, crosslinked-product charge `0`.
- Every two-port CU is normalized to explicit maps: port 1 is the
  previous/head-side connection and port 2 is the next/tail-side connection.
  The branching shorthand is normalized to `[*:1]C([*:2])C[*:3]`; its port 2
  connects to the crosslinker.
- The ordinary Foyer model consists of three complete ordered CRU copies. This
  provides full chemical context for five ordinary residue states:
  `CU0_START`, `CU0_NORMAL`, `CU1_NORMAL`, `CU2_NORMAL`, and `CU2_END`.
- The crosslinked Foyer model consists of two
  `CU1-CU2_BRANCH-CU0` segments connected through the aryl-diester
  crosslinker. It projects the `CU2_BRANCH` and `XLINK` residue states.
- Real Foyer validation succeeded for both complete models. The stock Foyer
  XML had blank atom definitions for its existing aryl-ester OPLS-AA types, so
  the workflow creates a hashed audit overlay defining:
  - aryl-ester carbonyl C as `opls_471`;
  - ester carbonyl O as `opls_466`;
  - ester single-bond O as `opls_467`.
  No nonbonded or bonded parameter values are changed by this overlay.
- Exact validated projection:
  - 54 atoms across the five ordinary residue states, all typed;
  - 21 atoms across `CU2_BRANCH` and `XLINK`, all typed.
- Atom typing and Foyer parameter application now pass, but this is not yet a
  complete generalized production force field. RESP execution, charge
  projection, `.rtp` writing, full 10-chain/DP150 construction with 120
  crosslinks, and GROMACS `grompp` validation still need to consume the new
  generalized artifacts.

## 2026-07-24: Meaning of the Ordinary Typing Model

- “Ordinary” means the uncrosslinked polymer residue states, not an isolated
  constitutional unit.
- The generated atom-typing oligomer is three complete consecutive CRUs:
  `H-[CU0-CU1-CU2]3-H`, or explicitly
  `H-[CH(Ph)-CH2-CH2-CH2-CH(OH)-CH2]3-H`.
- Its molecular formula is `C36H50O3` and it contains 89 explicit atoms.
- The projected residue states come from:
  - first `CU0`: `CU0_START`;
  - middle CRU's `CU0`, `CU1`, and `CU2`: the three `CU*_NORMAL` states;
  - final `CU2`: `CU2_END`.
- The remaining four CU instances are retained as real neighboring chemical
  context for Foyer but are not independently projected into residue files.
- A 2D rendering of the actual generated graph is stored as
  `runs/cop3_foyer_20260724/ordinary_typing_model_2d.png`.

## 2026-07-24: Meaning of the Crosslinked Typing Model

- The crosslinked typing model is the chemically complete local post-reaction
  product used by Foyer, not the full 10-chain simulation structure and not
  the RESP-capped QM model.
- Each local chain segment is
  `H-CU1-CU2_BRANCH-CU0-H`, because zero-based `branching_index=2` makes CU1
  the preceding constitutional unit and the next CRU's CU0 the following
  constitutional unit.
- Two such segments are connected through the aryl-diester linker:
  branch-C-O-C(=O)-para-C6H4-C(=O)-O-C-branch.
- The complete explicit model has formula `C32H38O4` and 74 atoms.
- Color convention in the new 2D rendering:
  - blue: preceding CU1 ethylene context;
  - red: post-reaction CU2 branching residue;
  - green: following CU0 styrene-like context;
  - orange: aryl-diester crosslinker.
- Residue atom types are projected from one `CU2_BRANCH` instance and the
  `XLINK` instance: 5 and 16 atoms respectively, all typed. The second branch
  provides its chemically equivalent environment without creating a duplicate
  residue definition. CU1/CU0 atoms are context-only here and obtain their
  residue definitions from the ordinary typing model.
- The actual rendering is stored as
  `runs/cop3_foyer_20260724/crosslinked_typing_model_2d.png`.

## 2026-07-24: Reconsidering the Crosslinked Typing Context

- The initial generalized implementation used the minimal local segments
  `H-CU1-CU2_BRANCH-CU0-H`. This choice came from the actual cyclic CU order:
  for zero-based `branching_index=2`, the immediate previous CU is CU1 and the
  immediate next CU is CU0 of the following CRU.
- This graph is sufficient to expose the immediate bonded environment of the
  branch and linker to Foyer, but its artificial H caps make CU1 look like a
  chain-start residue and CU0 look like a chain-end residue. Those terminal
  states do not occur in the specified copolymer.
- Therefore it does not literally implement the earlier user rule requiring a
  real `starting_residue-...-ending_residue` chain for crosslinked atom typing.
- The chemically and semantically preferable minimum chain is:
  `H-CU0_START-CU1_NORMAL-CU2_BRANCH-CU0_NORMAL-CU1_NORMAL-CU2_END-H`.
  Two such chains should be connected through the crosslinker at their
  `CU2_BRANCH` residues.
- The branch still has CU1 and CU0 as its immediate neighbors, so its Foyer
  assignment may remain unchanged. This must be demonstrated by an explicit
  old-versus-corrected atom-type comparison before the corrected model replaces
  the current generated artifact.

## 2026-07-24: Preferred CRU-Level Crosslinked Typing Model

- The user proposed and the design now prefers the symmetric CRU-level model:
  `starting_cap-CRU-CRU_BRANCH-CRU-ending_cap` for each of the two chains.
- For the current ordered three-CU system:
  - `CRU = CU0-CU1-CU2`;
  - `CRU_BRANCH = CU0-CU1-CU2_BRANCH`, because zero-based
    `branching_index=2`.
- Expanded, each typing chain is:
  `H-(CU0-CU1-CU2)-(CU0-CU1-CU2_BRANCH)-(CU0-CU1-CU2)-H`.
- The two middle `CU2_BRANCH` residues are connected through the separate
  aryl-diester crosslinker. At each end, the actual new bond is
  `branch carbon-O-C(=O)` because the terminal ester O belongs to the
  crosslinker input.
- This model is preferred because:
  - only chemically valid CU0 and CU2 positions receive real chain caps;
  - the branch is separated from both artificial caps by a complete CRU;
  - the ordinary and crosslinked typing models use the same three-CRU context;
  - recursive or longer-range Foyer SMARTS see a realistic polymer sequence;
  - the modestly larger graph has negligible cost compared with QM/MD stages.
- This larger graph is for Foyer atom typing only. The RESP model remains a
  separate, deliberately capped QM fragment and should not automatically be
  enlarged to three CRUs per chain.
- The implementation should replace the current minimal
  `H-CU1-CU2_BRANCH-CU0-H` Foyer model with this preferred CRU-level model and
  audit old-versus-new branch/linker atom-type assignments.

## 2026-07-24: Preferred Crosslinked Typing Model Implemented

- The generalized builder now creates two complete
  `H-CRU-CRU_BRANCH-CRU-H` chains and leaves the previous run artifacts
  untouched.
- Each chain has nine ordered CU residue instances. Only `CU2` in the middle
  CRU is replaced by the three-port branching state. The full model therefore
  has 19 residue instances including the separate crosslinker.
- The resulting explicit model has formula `C80H102O8`, 190 atoms, and 196
  bonds. Foyer successfully typed the complete graph.
- All 21 projected atoms in `CU2_BRANCH` and `XLINK` exactly match the atom
  types from the earlier minimal-context model; the comparison reports
  `21/21` matching and zero mismatches.
- Main validation output:
  `runs/cop3_cru_context_foyer_20260724/`.
- Assignment comparison:
  `runs/cop3_cru_context_foyer_20260724/minimal_vs_cru_context_type_comparison.json`.
- The corrected 2D rendering:
  `runs/cop3_cru_context_foyer_20260724/crosslinked_typing_model_2d.png`.
- The complete mainline smoke-test suite passes with the new 19-instance
  crosslinked-context assertion.

## 2026-07-24: Generalized RESP Model Design Shown

- The three-CU system requires five ordinary residue RESP models:
  - `CU0_START`: `starting_cap-CU0-resp_cap`, chemically
    H-CU0-CH3 (propylbenzene);
  - `CU0_NORMAL`: `resp_cap-CU0-resp_cap`,
    CH3-CU0-CH3 (2-phenylbutane);
  - `CU1_NORMAL`: `resp_cap-CU1-resp_cap`,
    CH3-CU1-CH3 (n-butane);
  - `CU2_NORMAL`: `resp_cap-CU2-resp_cap`,
    CH3-CU2-CH3 (2-butanol);
  - `CU2_END`: `resp_cap-CU2-ending_cap`,
    CH3-CU2-H (2-propanol).
- For each ordinary model, RESP-cap atoms are excluded from the residue charge
  sum. The retained residue, including a real H cap for a terminal residue,
  is constrained to the corresponding `CU_charge` target, currently zero.
- The crosslinked RESP model is:
  `CH3-branch_A-CH3 / aryl-diester / CH3-branch_B-CH3`, chemically
  di-sec-butyl terephthalate (`C16H22O4`, 42 explicit atoms).
- It contains four methyl RESP caps. The retained
  `branch_A + crosslinker + branch_B` atoms are constrained together to
  `crosslinker_charge=0`; this does not impose a separate fragment-level
  equality between branch A and branch B.
- Atom-level equivalence groups should be automatically suggested from
  chemical symmetry, written to the audit, and remain user-overridable.
- Rendered design artifacts:
  - `runs/cop3_resp_model_design_20260724/resp_models_overview_2d.png`;
  - `runs/cop3_resp_model_design_20260724/crosslinked_resp_model_2d.png`.
- Current capability boundary: these are reviewed molecular designs, not yet
  generalized ORCA/RESP execution artifacts. The scripts still need to build
  3D capped models, write ORCA inputs, collect ESP/RESP values, enforce
  equivalence/net-charge constraints, and project charges into residue tables.

## 2026-07-24: Whole-CRU RTP Residues Preferred

- The user identified that the complete ordered `CU0-CU1-CU2` CRU can and
  should be represented as one GROMACS RTP residue rather than three separate
  CU-level residues.
- The preferred polymer residue inventory becomes:
  - `CRU_START`: complete CRU with the real starting cap;
  - `CRU_NORMAL`: complete internal CRU;
  - `CRU_END`: complete CRU with the real ending cap;
  - `CRU_BRANCH`: complete CRU in which indexed CU2 is replaced by
    `CU2_BRANCH`;
  - `XLINK`: separate aryl-diester crosslinker residue.
- The ordinary Foyer model remains `H-CRU-CRU-CRU-H`, but assignments are now
  projected by whole CRU: first CRU to `CRU_START`, middle CRU to
  `CRU_NORMAL`, and last CRU to `CRU_END`.
- The preferred crosslinked Foyer model remains two
  `H-CRU-CRU_BRANCH-CRU-H` chains joined through `XLINK`, but the complete
  middle CRU is projected to `CRU_BRANCH`, not only the CU2 branch fragment.
- The canonical RESP model set is reduced to four calculations:
  - `starting_cap-CRU-resp_cap` for `CRU_START`;
  - `resp_cap-CRU-resp_cap` for `CRU_NORMAL`;
  - `resp_cap-CRU-ending_cap` for `CRU_END`;
  - two `resp_cap-CRU_BRANCH-resp_cap` fragments connected through `XLINK`
    for the crosslinked product.
- The previous five CU-level ordinary RESP models and the small
  di-sec-butyl-terephthalate crosslinked model are superseded as canonical RTP
  charge models. They remain useful only as diagnostics or smaller comparison
  calculations.
- With a whole-CRU RTP, CU0-CU1 and CU1-CU2 bonded terms are internal to the
  residue. Only CRU-to-CRU chain-boundary terms require RTP `-`/`+` references,
  while the branch-C to crosslinker-O bond remains a `specbond.dat` connection.
- Recommended charge policy:
  constrain the complete retained CRU to
  `CRU_charge = sum(CU_charge)` and report individual CU sub-sums. Exact
  per-CU sub-charge constraints should be optional rather than automatic,
  because RESP charge can redistribute across covalent CU boundaries.
- The generalized implementation and previously rendered RESP figures still
  use CU-level projection and must be refactored before they can be described
  as the accepted whole-CRU workflow.

## 2026-07-24: Whole-CRU Foyer and RESP Refactor Completed

- The generalized workflow now treats ordered `CU0-CU1-CU2` as one residue
  while retaining CU-level atom provenance internally.
- Final RTP-state inventory is five states:
  `CRU_START`, `CRU_NORMAL`, `CRU_END`, `CRU_BRANCH`, and `XLINK`.
- The ordinary typing graph contains nine CU component instances grouped into
  three CRU residue instances. Foyer projects:
  - 30 atoms to `CRU_START`;
  - 29 atoms to `CRU_NORMAL`;
  - 30 atoms to `CRU_END`.
- The crosslinked typing graph contains 19 component instances grouped into
  seven residues: three CRUs per chain plus `XLINK`. Foyer projects:
  - 27 atoms to the complete `CRU_BRANCH`;
  - 16 atoms to `XLINK`.
- All projected atom names are unique inside their whole-CRU residue and all
  projected atoms have Foyer types.
- Residue regrouping did not alter atom typing: all 89 ordinary-model and all
  190 crosslinked-model assignments exactly match the preceding validated run.
- Four whole-CRU RESP models are generated as 3D MOL2/XYZ graphs plus ORCA
  inputs using B3LYP/6-311G(d,p), Opt, Freq, and SMD water:
  - `cru_start_resp`: `C13H20O`, 30 retained + 4 cap atoms;
  - `cru_normal_resp`: `C14H22O`, 29 retained + 8 cap atoms;
  - `cru_end_resp`: `C13H20O`, 30 retained + 4 cap atoms;
  - `cru_branch_crosslink_resp`: `C36H46O4`, 70 retained + 16 cap atoms.
- `resp_charge_constraints.json` constrains each retained ordinary CRU to
  `sum(CU_charge)=0` and the retained two-branch-plus-linker product to
  `crosslinker_charge=0`. CU sub-sums are report-only by default.
- `resp_equivalent_atoms.json` contains graph-symmetry-based, user-overridable
  equality suggestions separated between retained and RESP-cap regions.
- Accepted run:
  `runs/cop3_whole_cru_foyer_resp_20260724/`.
- Atom-type grouping regression:
  `runs/cop3_whole_cru_foyer_resp_20260724/whole_cru_grouping_type_regression.json`.
- The complete smoke-test suite passes. ORCA inputs are generated but have not
  been executed in this run; production RTP charge insertion therefore remains
  pending actual RESP results.

## 2026-07-24: Proposed 10-Chain, 50-CRU, 100-Crosslinker Goal

- The requested production system is:
  - 10 polymer chains;
  - 50 complete CRUs per chain;
  - each CRU is ordered `CU0-CU1-CU2`;
  - therefore 150 CUs per chain, 500 CRUs and 1500 CUs in total;
  - 100 separate aryl-diester crosslinkers;
  - each crosslinker connects two `CRU_BRANCH` residues on different chains.
- The first requested CU string was written
  `[*]C(c1cccccc1)C[*]`. This is not the intended phenyl unit: it contains
  seven aromatic carbons and fails RDKit validation. The accepted phenyl input
  remains `[*]C(c1ccccc1)C[*]`.
- The requested underscore-style options
  (`--branching_residue`, `--branching_index`, `--CU_charge`,
  `--starting_cap`, `--resp_cap`, `--ending_cap`, and
  `--crosslinker_charge`) should be accepted as CLI aliases while retaining
  the existing hyphenated forms.
- One hundred crosslinkers require 200 branch endpoints. A balanced selector
  can assign exactly 20 internal `CRU_BRANCH` residues per chain. Excluding the
  first and last CRU avoids combined start/branch and end/branch RTP states.
- The resulting whole-CRU residue inventory is expected to be:
  - 10 `CRU_START`;
  - 280 `CRU_NORMAL`;
  - 10 `CRU_END`;
  - 200 `CRU_BRANCH`;
  - 100 `XLINK`.
- Crosslink selection should prioritize interchain links, prohibit self-links
  and duplicate use of a branchable CRU, balance 20 endpoints per chain, and
  use geometric proximity without making geometry a rejection bottleneck.
- The goal-mode implementation must continue from the validated whole-CRU
  chemical input/Foyer/RESP-input package and add:
  ORCA/RESP execution and constrained charge projection, production RTP/HDB/
  specbond files, 10x50 chain construction and packing, 100-crosslink
  placement/selection, `pdb2gmx` topology generation, parameter completeness,
  the validated cleanup loop, and final topology/geometry/energy QC.
- Existing dated workflows and validated runs must remain untouched; new
  implementation and run evidence should use new paths inside the mainline.

## 2026-07-24: Cleanup Execution in the Previous Goal Run

- The final accepted PE aromatic `10 chains x DP150 x 120 crosslinkers` run did
  execute the real cleanup controller, rather than only reusing regression
  evidence.
- Initial QC on `conf.gro` found `bond_fail_count=0` and
  `piercing_count=0`. Consequently, the conditional geometric repair and
  InterMol/LAMMPS soft stages were correctly skipped:
  `repair_rounds=0` and `soft_stage_executed=false`.
- The workflow then performed one real, unconstrained, three-dimensional
  GROMACS L-BFGS energy minimization using one GPU and eight CPU threads.
- Final QC passed with `missing_params=0`, `bond_fail_count=0`,
  `piercing_count=0`, no missing/failing/warning angles, and
  `Fmax=97.507835 kJ mol^-1 nm^-1`.
- Therefore, the cleanup workflow ran through its clean fast path. It did not
  exercise the LAMMPS repair branch for this particular structure because no
  repairable defect was detected before energy minimization.

## 2026-07-24: Agreed Target for Today's Work

- Continue from the validated whole-CRU input, Foyer typing, and RESP-model
  generation work rather than starting a separate implementation.
- Chemical input:
  - `--CRU '[*]C(c1ccccc1)C[*]' '[*]CC[*]' '[*]C(O)C[*]'`;
  - `--branching_residue '[*]C[*]C[*]'`;
  - zero-based `--branching_index 2`;
  - `--crosslinker '[*]OC(=O)c1ccc(cc1)C(=O)O[*]'`;
  - `--CU_charge 0 0 0`;
  - `--starting_cap H --resp_cap CH3 --ending_cap H`;
  - `--crosslinker_charge 0`.
- Build 10 chains, each containing 50 complete three-CU CRUs, and connect the
  chains with 100 separate crosslinkers through 200 post-reaction branch
  sites.
- Complete the real ORCA/RESP calculation and constrained charge projection,
  including auditable net-charge and equivalent-atom constraints.
- Produce production whole-CRU start, normal, end, and branch-state RTP/HDB
  definitions, crosslinker definition, special-bond rules, Foyer-derived atom
  types, and complete bonded/improper parameters.
- Construct and pack the uncrosslinked chains, select and place 100
  crosslinkers, remove displaced atoms before `pdb2gmx`, create the special
  bonds, and require parameter completeness.
- Run the validated cleanup controller on the resulting structure:
  initial QC, conditional geometric repair and InterMol/LAMMPS soft treatment,
  GROMACS ordinary L-BFGS EM, and final bond/piercing/angle/energy QC.
- Keep older validated workflows unchanged and place all new implementation,
  run products, and machine-readable audits inside a new mainline path.

## 2026-07-24: Goal File for the 10x50x100 Run

- `goal_20260724_0.md` now defines the complete three-CU copolymer production
  task.
- It explicitly distinguishes the already validated whole-CRU/Foyer/ORCA-input
  foundation from the still-required real ORCA/RESP, force-field, target-build,
  topology, cleanup, and final-QC stages.
- Full completion requires the actual 10-chain, 50-CRU-per-chain,
  100-crosslinker post-EM structure to pass topology and structural QC. Merely
  generating scripts, quantum inputs, placeholder charges, or copied
  regression evidence cannot satisfy the goal.

## 2026-07-24: Meaning of the RDKit "Can't kekulize mol" Message

- The message came from deliberate negative validation tests, not from the
  accepted three-CU production input or its ORCA calculations.
- The rejected strings included aromatic ring notation with seven aromatic
  carbon tokens, such as `[*]C(c1cccccc1)C[*]`, and an earlier malformed
  aromatic crosslinker shorthand. RDKit cannot assign a chemically consistent
  alternating bond representation to those graphs and reports that it cannot
  kekulize the molecule.
- The corrected phenyl-containing CU,
  `[*]C(c1ccccc1)C[*]`, parses successfully and was also typed successfully by
  Foyer.
- Expected invalid-input tests should retain an explicit, auditable workflow
  error while suppressing RDKit's low-level stderr message. The validation
  parsing calls were therefore wrapped with `rdBase.BlockLogs()`; this changes
  only console noise and does not weaken validation.

## 2026-07-24: Completed 10x50x100 Three-CU Production Run

- All four B3LYP/6-311G(d,p), SMD-water, Opt/Freq/native-RESP calculations
  completed normally. The start model encountered an ORCA 6.1.1 parallel
  `orca_prop_mpi` segmentation fault while forming the HCore/overlap Hessian.
  Its failed output was preserved, and the same optimized structure, method,
  solvent, frequency calculation, and RESP calculation were rerun with one
  ORCA process. The serial run passed the failing Hessian stage and terminated
  normally.
- Frequency counts were 102 for the start model, 111 for the normal model, 102
  for the end model, and 258 for the crosslinked model. No model had a
  significant imaginary frequency.
- ORCA-native RESP plus deterministic graph-equivalence/net-charge projection
  passed with a maximum residual of `4.44e-16 e`. The three-decimal
  crosslinked-state charges sum as `+0.416 - 0.832 + 0.416 = 0.000 e`.
- The real minimal `pdb2gmx` test created both expected branch-C--linker-O
  bonds with valid endpoint valences and 44 active impropers. Its first
  `grompp` run exposed two symmetry-equivalent missing ester angles and two
  symmetry-equivalent proper torsions.
- A later controlled test corrected the initial bonded-class diagnosis.
  `C_2` and `O_2` are standard GROMACS OPLS-AA bonded classes for
  `opls_465` and `opls_466`, and the accompanying `ffbonded.itp` contains
  ester terms indexed with these classes. The temporary one-sided
  `opls_466: O_2 -> O` override created mixed `C_2-O` lookups and caused the
  missing interactions. Production generation now preserves both source
  classes and records a read-only `bonded_class_consistency_audit.json`.
- After that correction, both the minimal topology and the full target passed
  `pdb2gmx/grompp`. The full model contains 15,720 atoms, 3,800 active
  impropers, exactly 200/200 expected special bonds, no unexpected endpoint
  bonds, and zero missing or ambiguous parameters.
- Initial target QC found 20 bond failures, 13 all-bonds ring piercings, 698
  angle failures, and zero planarity failures. One rigid-ring push stage
  cleared all piercings; this intentionally increased temporary bond failures
  to 93. One eight-rank InterMol/LAMMPS soft stage then reduced both bond
  failures and piercings to zero.
- One ordinary, unconstrained, three-dimensional GPU GROMACS L-BFGS
  minimization with eight CPU threads reached
  `Fmax = 99.572243 kJ mol^-1 nm^-1`. Final QC reports zero missing
  parameters, bond failures, all-bonds piercings, angle failures, and
  planarity failures. The maximum final planar-center displacement is
  `0.08145 A`.
- The final mainline smoke/native/protected-hash regression audit passed, and
  all 18 criteria in `goal_20260724_0_completion_audit.json` passed.

## 2026-07-25: Independent Improper-Dihedral Completeness Check

- A successful `grompp` run proves that listed improper terms have parameters,
  but does not by itself prove that every chemically required improper was
  generated. The final 10-chain, 50-CRU, 100-crosslinker topology was therefore
  checked directly against its atom types and bond graph.
- This chemistry contains 3,600 aromatic-carbon planar centers: 3,000 from the
  500 CRU phenyl rings and 600 from the 100 crosslinker phenyl rings. It also
  contains 200 ester-carbonyl planar centers from the two carbonyls in each of
  the 100 crosslinkers. Thus, 3,800 impropers are required.
- The production topology contains exactly 3,600
  `improper_Z_CA_X_Y` terms and 200 `improper_O_C_X_Y` terms. A
  graph-based center audit found zero missing centers, zero duplicate centers,
  zero ambiguous centers, zero incorrect macros, and zero impropers centered
  on an unexpected atom type. Every improper's inferred center is bonded to
  all three outer atoms.
- `pdb2gmx` may reorder the four atom indices of an improper, so the center
  cannot safely be inferred from a fixed topology column. The independent
  check inferred it as the unique atom bonded to the other three atoms.
- The same fixed-column assumption was found in `planarity_qc.py`. It did not
  omit topology terms, and the four-atom coplanarity result remained valid, but
  it could misidentify the named center atom. The parser now infers the center
  from the topology bond graph. A regression test covers centers appearing in
  different topology columns. Rechecking the full final structure still gives
  3,800 terms, zero warnings, zero failures, and a maximum out-of-plane
  displacement of `0.08145 A`; the full mainline smoke suite passes.
- OPLS-AA does not use impropers to preserve chirality, and the accepted input
  does not contain planar nitrogen or non-aromatic alkene classes. Therefore,
  the aromatic and carbonyl terms above are complete for this specific
  chemistry. This is not yet a general completeness proof for future inputs
  containing additional planar-center classes such as amides, imines, nitro
  groups, or isolated C=C bonds; generalized generation must enumerate those
  classes from the molecular graph and force-field rules.

## 2026-07-25: Recommended Crosslinked-Polymer Validation Ladder

- Additional systems should be selected by the new capability they test, not
  only by polymer popularity. The current evidence already covers direct-C-C
  PE, aromatic PS/linker behavior, and a neutral heteroatom-containing
  three-CU copolymer with an aryl-diester linker.
- Recommended immediate tests:
  1. PMMA or PHEMA crosslinked with EGDMA. This is structurally close to the
     current residue/linker workflow but adds ester-rich, alpha-substituted
     methacrylate environments and a more crowded backbone.
  2. Silane-crosslinked PE with an explicit final `Si-O-Si` bridge. This tests
     a new element, siloxane atom typing, parameters, hydrolysis/condensation
     product-state definition, and potentially multifunctional Si centers.
  3. Sulfur-crosslinked cis-1,4-polyisoprene, beginning with one fixed disulfide
     architecture and later adding different `S_x` bridge lengths. This tests
     alkene planarity/impropers, stereochemistry, sulfur parameters, and
     multiple chemically plausible attachment states.
- Recommended second-stage tests:
  4. DGEBA-DETA or DGEBF-DETDA epoxy-amine. Epoxide ring opening and sequential
     primary-to-secondary-to-tertiary amine reactions require multiple
     pre/post-reaction templates and state transitions, which deliberately
     exceed the present single replacement/special-bond model.
  5. A polyurethane thermoset formed from hydroxyl-functional precursors and a
     multifunctional isocyanate. This tests asymmetric reactive partners,
     urethane C/N/O planar centers, inter-residue impropers, and functionality
     greater than two.
  6. PEGDA or a related water-swollen acrylate hydrogel. This should be a late
     topology/solvation challenge because real PEGDA networks can contain
     extended polyacrylate junctions, loops, dangling ends, and explicit water,
     rather than only ideal point crosslinks.
- A charged or coordination-linked system such as PVA/borate is useful after
  the covalent cases. It tests nonzero residue charge, counterion insertion,
  and state-dependent coordination, but a permanently bonded classical
  topology is an additional modeling assumption that must be stated.
- The minimum high-value sequence is therefore:
  `PMMA/PHEMA-EGDMA -> silane-PE -> sulfur-polyisoprene -> epoxy-amine`.
  Passing these four would demonstrate substantially more transferability than
  adding several more direct-C-C polyolefin examples.
- Every new chemistry should be tested at several conversion/crosslink-density
  levels and with independent seeds. Acceptance should include atom mapping
  and valence, generated-versus-expected improper coverage, RESP constraints,
  parameter completeness, charge/counterion balance, network connectivity and
  loop statistics, geometry QC, ordinary EM, short NPT stability, and at least
  one experimental property comparison.

## 2026-07-26: Proposed PMMA/PHEMA-EGDMA Chemical Inputs

- EGDMA should be decomposed at its two ester `C(=O)-O` bonds for the current
  three-port branch/two-port linker convention. Each selected polymerized
  methacrylate half remains in a branch residue, while the central linker body
  is `O-CH2-CH2-O`.
- Current mapped-port semantics are:
  - ordinary CRU ports 1 and 2: previous and next chain connections;
  - branch ports 1 and 3: previous and next chain connections;
  - branch port 2: carbonyl-carbon crosslink endpoint;
  - linker ports 1 and 2: the two terminal ester-oxygen endpoints.
- Proposed PMMA inputs:
  - `CRU = [*:1]CC(C)(C(=O)OC)[*:2]`;
  - `branching_residue = [*:1]CC(C)(C(=O)[*:2])[*:3]`;
  - `crosslinker = [*:1]OCCO[*:2]`.
- Proposed PHEMA inputs use the same branch/linker split, but use
  `CRU = [*:1]CC(C)(C(=O)OCCO)[*:2]` for the hydroxyethyl side group.
- Both use `branching_index=0`, `CU_charge=0`, H start/end caps, CH3 RESP caps,
  and crosslinked retained-region target charge 0. Explicit mapped ports are
  preferred over unmapped dummies for this three-port decomposition.
- Both inputs were exercised against the actual mainline parser. They passed
  chemical validation, ordinary/crosslinked model assembly, and generation of
  the four whole-CRU RESP models. The assembled capped crosslinked RESP model
  is `C14H26O4`; removing its four methyl RESP caps gives the expected neutral
  polymerized EGDMA unit `C10H14O4`.
- The current optional Foyer stage does not yet pass. Its existing overlay is
  specific to the preceding aryl-ester system, and Foyer reports unresolved
  aliphatic ester carbonyl C/O atoms for both PMMA and PHEMA. A reviewed
  methacrylate/alkyl-ester OPLS-AA typing overlay and subsequent bonded/improper
  completeness audit are required before these inputs can run through the
  production force-field/topology workflow.
- More specifically, the three-CRU ordinary typing probe reports six
  unresolved atoms for each polymer: one ester carbonyl C and one carbonyl O
  per CRU. The local 10Q5 force field contains all-atom ester entries such as
  `opls_465` (general ester carbonyl C), `opls_466` (carbonyl O), `opls_467`
  (single-bond ester O), and context-specific alkoxy C/H entries. However,
  several corresponding Foyer XML `AtomTypes` records have no SMARTS
  definitions. The current overlay defines `opls_471/466/467` only for the
  earlier aryl-ester context, so its carbonyl pattern intentionally does not
  match a methacrylate carbonyl attached to an sp3 backbone carbon.
- The repair is therefore to add and audit chemical-recognition SMARTS for the
  existing all-atom aliphatic-ester types, not to silently assign arbitrary new
  force-field constants. Atoms receiving generic fallback types, especially
  the single-bond ester O and adjacent alkoxy carbon, must also be checked for
  chemical correctness even if Foyer does not list them as unresolved.
- H chain-end caps are a valid idealized test convention, but actual radical
  polymerization end groups depend on initiator and termination chemistry and
  should remain user-overridable in later experimental models.

## 2026-07-26: Why Foyer Misses a Common Aliphatic Ester

- The user's concern is valid: `sp3-C-C(=O)-O-R` is a common chemical
  environment. The failure is not caused by rarity or an invalid PMMA/PHEMA
  graph.
- Foyer keeps chemical recognition and force-field parameters as separate XML
  layers. An OPLS atom type may have nonbonded and bonded constants while its
  `<Type>` entry still lacks the SMARTS `def` needed for automatic assignment.
- The installed Foyer source explicitly skips empty SMARTS definitions during
  rule loading. Its packaged OPLS-AA XML contains many placeholder atom types;
  for example, the general all-atom ester entries `opls_465` and related
  context-specific alkoxy entries exist but have empty `def` attributes.
- The preceding xpoly overlay supplied SMARTS only for the required aryl ester.
  Its `opls_471` rule requires the carbonyl C to be attached to an aromatic
  six-membered-ring carbon, so it correctly rejects the methacrylate
  carbonyl attached to an sp3 backbone carbon. The dependent carbonyl-O rule
  then also cannot match.
- Thus this is an incompleteness in the current machine-readable Foyer OPLS-AA
  typing coverage, not a missing chemical motif in OPLS-AA itself. The correct
  remedy is a reviewed aliphatic-ester SMARTS overlay with explicit precedence
  and single-molecule regression tests, followed by bonded/improper parameter
  completeness checks.

## 2026-07-26: Distinguishing Two Unrelated Projects Named Foyer

- The repository `https://github.com/foyer-rs/foyer` was checked directly. It
  is a Rust hybrid in-memory/disk cache library inspired by CacheLib and
  Caffeine. Its documented features concern cache algorithms, concurrency,
  NVMe/disk storage, serialization, and observability.
- It is unrelated to molecular simulation and does not provide SMARTS atom
  typing, OPLS-AA force fields, or chemical topology generation.
- The molecular atom-typing package used by xpoly is instead
  `https://github.com/mosdef-hub/foyer`, documented at
  `https://foyer.mosdef.org/`. That project explicitly describes its bundled
  OPLS-AA support as partial and uses XML `def` SMARTS plus `overrides` for
  chemical atom-type recognition.
- Therefore, `foyer-rs/foyer` cannot solve the PMMA/PHEMA ester typing gap; the
  aliphatic-ester SMARTS work belongs in a force-field XML consumed by
  `mosdef-hub/foyer` or in another chemistry-aware atom-typing engine.

## 2026-07-26: Correction After Checking Current mosdef-hub/foyer

- The correct molecular-simulation repository is
  `https://github.com/mosdef-hub/foyer`. The preceding diagnosis of the
  aliphatic-ester failure was based on the Foyer installation on this machine,
  not on the current upstream repository.
- The installed package is Foyer `0.7.6`. Its bundled `oplsaa.xml` has blank
  atom-type definitions for `opls_465`, `opls_466`, `opls_467`, `opls_468`,
  `opls_469`, and `opls_490`; this explains why the local PMMA/PHEMA probes
  could not recognize the common ester environment.
- The current upstream `main` version of `foyer/forcefields/xml/oplsaa.xml`
  already supplies SMARTS definitions for these types. In particular,
  `opls_465/466/467` represent the ester carbonyl C, carbonyl O, and
  single-bond ester O; `opls_468/469/490` cover relevant methoxy/ethoxy C/H
  environments. Therefore, it is incorrect to conclude that current upstream
  Foyer lacks general aliphatic-ester recognition solely from the old local
  probe.
- Feeding the current upstream XML to the installed `0.7.6` engine is not a
  valid compatibility test. It fails during XML validation because that old
  engine rejects the current root-level `combining_rule` attribute, before
  atom typing begins.
- The next valid test is to install and pin a modern Foyer release compatible
  with its current XML, then rerun the PMMA and PHEMA ordinary and crosslinked
  typing models. A custom aliphatic-ester SMARTS overlay should be considered
  only if chemically unresolved atoms remain after that test.
- The mainline function `prepare_aryl_ester_foyer_xml()` also needs revision.
  It assumes `opls_466/467/471` are blank and replaces their definitions with
  an aryl-specific overlay. Applied to a current upstream XML, this would
  narrow or overwrite generalized upstream definitions and can fail its
  blank-entry assumption. The production path should preserve current
  upstream rules and make any version-specific compatibility overlay explicit,
  hash-audited, and conditional.

## 2026-07-26: Foyer 1.1.0 Upgrade and Mainline Validation

- A project-local Conda environment was created at
  `Crosslink_everything/.conda_xpoly` with Python 3.11, Foyer 1.1.0, RDKit
  2026.03.4, pytest 9.1.1, and an editable installation of xpoly-mainline.
  The old Foyer 0.7.6 installation in the base environment was left untouched.
- The reproducible dependency specification is recorded in
  `xpoly_mainline_20260718/environment.yml` with Foyer pinned to 1.1.0.
- Foyer 1.1.0 writes parameter-completeness warnings to stdout before the JSON
  atom-type result. Both xpoly Foyer adapters now parse the last complete JSON
  line while retaining stdout/stderr in their audits.
- The legacy aryl-ester overlay is now conditional. It is applied only to XML
  records whose atom-type definitions are blank; modern upstream SMARTS are
  returned unchanged. Tests cover both modern and legacy XML behavior.
- Atom typing and bonded-parameter validation are now explicitly separated.
  The atom-typing adapter disables Foyer's bond/angle/dihedral assertions and
  labels its scope `atom_type_assignment_only`. The parameter-readiness audit
  no longer claims bonded completeness merely because every atom was typed.
- Direct modern-Foyer probes assigned types to every atom in all four models:
  PMMA ordinary 47/47, PMMA crosslinked 92/92, PHEMA ordinary 59/59, and PHEMA
  crosslinked 108/108. This confirms that current Foyer recognizes the ester
  atom environments that failed with the old installation.
- The existing three-CU aryl-ester crosslinked model also exposed two missing
  angle parameters during strict Foyer parametrization. This is a bonded
  parameter-completeness issue rather than an unresolved atom-type issue and
  must remain visible to the later strict parameter audit.
- Validation after the upgrade passed: four focused pytest checks passed, and
  `tests/run_smoke_tests.py` completed with `smoke tests passed` in the new
  environment.

## 2026-07-26: PMMA/PHEMA-EGDMA Atom-Typing Status

- With Foyer 1.1.0 and its bundled current OPLS-AA XML, the generated PMMA and
  PHEMA ordinary and EGDMA-crosslinked typing models have no untyped atoms:
  PMMA ordinary 47/47, PMMA crosslinked 92/92, PHEMA ordinary 59/59, and PHEMA
  crosslinked 108/108 atoms were assigned types.
- The expected ester environments receive current Foyer types including
  `opls_465` (ester carbonyl C), `opls_466` (carbonyl O), `opls_467`
  (single-bond ester O), and the relevant `opls_468/469/490` alkoxy C/H types.
- Therefore the atom-typing stage for these four generated models is now
  operational. This result does not by itself certify production readiness:
  atom-type chemical review, RESP charge generation, improper coverage, strict
  bonded-parameter completeness, generated RTP/topology checks, and GROMACS
  validation remain separate acceptance stages.
## 2026-07-26: Recommended chemistry validation ladder after PMMA/PHEMA-EGDMA

The next systems should be selected as a validation ladder: each system should add one major chemical or topological difficulty instead of merely adding another polymer name.

Recommended order:

1. **PS crosslinked by p-DVB**: reuse the existing PS-DVB work and test aromatic atom typing, aromatic impropers, para-substituted rings, ring-piercing detection/repair, and neutral RESP constraints. This is the best immediate next system because much of its chemistry and model construction has already been developed.
2. **Silane-crosslinked PE**: test Si/O atom types and parameters, hydrolyzed/condensed silane states, Si-O-Si bridges, and special-bond construction while retaining a simple hydrocarbon backbone.
3. **Sulfur-cured cis-1,4-polyisoprene**: test alkene-adjacent environments, stereochemistry, different sulfur bridge lengths and architectures, and reaction-site selection on an unsaturated backbone.
4. **DGEBA-DETA epoxy-amine network**: test genuine reaction-state transformations rather than simple residue substitution: epoxide ring opening, C-N bond creation, hydroxyl creation, and primary-to-secondary-to-tertiary amine state changes. This requires a more general reaction-template/state-transition layer.
5. **Polyurethane network** from a diol/polyol and diisocyanate: test asymmetric reactants, urethane C/N/O environments, multifunctional branching, and inter-residue bonded terms/impropers. This also belongs after reaction templates are generalized.
6. **PEGDA hydrogel**: test solvent-containing networks, conversion-dependent topology, loops and dangling ends, and water-sensitive properties. This is a topology/solvation validation rather than only a force-field typing test.
7. **Sulfonated PS-DVB with counterions**: test nonzero residue charges, explicit counterions, hydration, and charge-neutrality auditing. This should be attempted after the neutral PS-DVB workflow is stable.

Correction after reviewing the completed project scope: **PS-DVB has already been tested** and should remain a permanent aromatic-network regression case rather than being counted as a new target. The recommended sequence of new systems is therefore **silane-PE -> sulfur-polyisoprene -> DGEBA-DETA -> polyurethane -> PEGDA -> charged sulfonated PS-DVB**. PMMA/PHEMA-EGDMA should first be completed beyond atom typing through RESP, bonded-parameter, RTP/topology, network-generation, cleanup, and final-QC validation.

For every chemistry, validation should proceed through the same levels: isolated post-reaction fragment; capped RESP and atom-typing models; two-chain smoke test; multiple independently generated network seeds; complete bonded/improper parameter audit; `pdb2gmx`/`grompp`; cleanup and final geometry QC; short finite-temperature stability test; and only then a larger production model and property validation.

### Qualification: how PEGDA forms a network

PEGDA is not normally a separate crosslinker added to pre-existing linear PEG chains. A PEGDA macromer has an acrylate group at each end:

`CH2=CH-C(=O)-O-(CH2-CH2-O)n-C(=O)-CH=CH2`

Under radical, commonly photoinitiated, polymerization, each terminal acrylate `C=C` group can be incorporated into a growing polyacrylate backbone. If both ends react into different network strands, the intervening PEG segment is an elastically active bridge. Reaction of only one end creates a dangling PEGDA segment; reaction of both ends into the same local strand can create a loop; residual unreacted acrylates are also possible.

Consequently PEGDA is a later-stage test for a radical-network construction engine, not an immediate example of the present preformed-polymer/residue-replacement protocol. Correct support needs explicit pre- and post-reaction acrylate states, conversion control, reaction-site pairing/propagation, PEG spacer length, loops, dangling ends, and water. It should not be presented as a simple `normal_repeat_residue + crosslinker` case unless PEGDA is instead used as a difunctional comonomer to crosslink another vinyl monomer system.

## 2026-07-29: Revisiting the Next Chemistry Test Recommendation

- The discussion log was checked before choosing the next system. The recorded
  validation ladder after PMMA/PHEMA-EGDMA was:
  `silane-PE -> sulfur-polyisoprene -> DGEBA-DETA epoxy-amine -> polyurethane
  -> PEGDA -> charged sulfonated PS-DVB`, with PS-DVB kept as an already
  completed aromatic-network regression case.
- Later discussion established that Si-containing systems should be skipped for
  now until OPLS-AA/GROMACS/Foyer Si atom-type and bonded-parameter coverage is
  reviewed. Therefore silane-PE is not the best immediate next target despite
  being high-value.
- The practical next target from the recorded ladder is therefore
  sulfur-cured cis-1,4-polyisoprene, starting from one fixed disulfide bridge
  architecture. It adds sulfur atom types, alkene-adjacent environments,
  stereochemistry, and variable sulfur bridge length as future extensions while
  staying closer to the current covalent residue/linker workflow than
  epoxy-amine or polyurethane reaction-template networks.
- PVA-glutaraldehyde remains an interesting additional candidate, but it was
  not part of the earlier recorded priority ladder and its acetal/hemiacetal
  product-state definition should be clarified before treating it as the next
  canonical validation target.

#### Meaning of “polyacrylate strand”

An acrylate group has the form `CH2=CH-C(=O)-O-R`. During radical addition polymerization, its vinyl carbons become part of a saturated carbon backbone:

`n CH2=CH-C(=O)-O-R -> [-CH2-CH(C(=O)-O-R)-]n`

The continuous `-CH2-CH-CH2-CH-...` portion is the polyacrylate backbone. A “polyacrylate strand” means a covalently continuous portion of this backbone, often considered between network junctions. It is produced in situ during PEGDA curing, not supplied as a separate starting polymer. For PEGDA, `R` leads through the PEG spacer to a second acrylate group. When that second group also polymerizes into another backbone portion, the PEG spacer connects the two portions.

### Representing an idealized PEGDA-derived network with the current branch/linker model

The user proposed:

```text
CRU                 = [*]CC(C(=O)OC)[*]
branching_residue   = [*]CC(C(=O)[*])[*]
branching_index     = 0
crosslinker         = [*]OCCOCCOCCOCCO[*]
CU_charge           = 0
starting_cap        = H
resp_cap            = CH3
ending_cap          = H
crosslinker_charge  = 0
```

This is a chemically useful post-reaction decomposition. The CRU is a polymerized methyl-acrylate repeat, `-CH2-CH(C(=O)OCH3)-`. Replacing it with the branching state removes the methyl ester substituent from that site and exposes the ester carbonyl connection. Joining branch port 2 to a terminal O of the PEG linker restores `C(=O)-O-PEG-O-C(=O)` between two polymerized acrylate residues. The resulting retained graph has the correct connectivity of a PEGDA-derived bridge.

Explicit mapped forms are preferred for auditability:

```text
CRU                 = [*:1]CC(C(=O)OC)[*:2]
branching_residue   = [*:1]CC(C(=O)[*:2])[*:3]
crosslinker         = [*:1]OCCOCCOCCOCCO[*:2]
```

Here branch ports 1 and 3 are the previous/next polyacrylate-backbone connections, and branch port 2 is the carbonyl-C-to-linker-O connection. The supplied linker contains four ethylene-glycol units; PEGDA spacer length or a length distribution must be made explicit for a particular material.

An actual run of these exact unmapped inputs through the current `copolymer-input --run-foyer` path passed on 2026-07-26. The input was normalized to the mapped forms above; the ordinary model was fully assigned by Foyer (`38/38` atoms), the crosslinked model was fully assigned (`95/95` atoms), and four RESP model/ORCA input sets were generated. This demonstrates graph construction and atom-typing compatibility. It does not yet establish bonded/improper parameter completeness, fitted RESP charges, production RTP/specbond topology, `grompp`, or network cleanup/MD stability.

The material interpretation depends on branch conversion:

- If unreplaced `C(=O)OCH3` repeats remain, the model represents poly(methyl acrylate) copolymerized/crosslinked with PEGDA, not neat PEGDA.
- An idealized fully reacted neat PEGDA network can use the same graph decomposition if essentially every acrylate-derived repeat is a branch endpoint and the endpoints are paired through PEG linkers. In that use, methyl-acrylate residues are temporary construction placeholders rather than actual retained chemistry.
- A realistic partial-conversion neat PEGDA network additionally needs one-end-reacted/dangling PEGDA states, unreacted terminal acrylates, intramolecular loops, and conversion/topology controls. An unreplaced methyl ester is not chemically equivalent to an unreacted PEGDA acrylate end.

Therefore the current architecture can construct an idealized post-cure PEGDA connectivity without simulating radical kinetics, but realistic incomplete PEGDA curing requires additional residue/reaction states.

#### Does the proposed input describe real crosslinked PEGDA?

At the level of one fully reacted PEGDA molecule, yes. Combining two instances of
`[*:1]CC(C(=O)[*:2])[*:3]` with
`[*:1]OCCOCCOCCOCCO[*:2]` produces two polymerized acrylate backbone units joined by the expected `C(=O)-O-PEG-O-C(=O)` spacer. This local covalent graph is the correct fully reacted PEGDA bridge.

At the complete-material level, the answer depends on how the states are populated:

- A pure, idealized, fully reacted PEGDA network should contain two branch endpoints for every PEG linker and essentially no retained methyl-acrylate `C(=O)OCH3` ordinary residues. Algorithmically, a temporary methyl-acrylate backbone may be built first, but all relevant repeats must be replaced by branch states; each pair plus one linker corresponds to one PEGDA precursor molecule.
- If ordinary `[*]CC(C(=O)OC)[*]` residues remain in the final topology, the final chemistry is poly(methyl acrylate-co-PEGDA), not pure PEGDA, because PEGDA does not generate methoxy ester side groups.
- A real incompletely cured PEGDA sample needs additional states for unreacted PEGDA, one-end-reacted pendant PEGDA, residual vinyl groups, loops, soluble material, initiator/termination fragments, tacticity, and potentially a distribution of PEG spacer lengths. These features are not encoded by the proposed three strings alone.

Thus the proposed representation is an exact local graph for fully reacted bridges and a reasonable ideal-network approximation when branch occupancy and linker stoichiometry are enforced. It is not, by itself, a statistical reconstruction of an arbitrary experimental PEGDA hydrogel.

#### Should every CRU be crosslinked in neat PEGDA?

For neat PEGDA, every repeat that is incorporated into a polyacrylate backbone originates from one reacted PEGDA acrylate end and must therefore carry a PEG-containing side connection. In the current construction abstraction, every such backbone repeat should be a PEGDA-derived branch state; retained methyl-acrylate `C(=O)OCH3` ordinary CRUs would incorrectly introduce a methyl-acrylate comonomer.

However, “every backbone repeat is a branch state” does not mean “every repeat is an elastically effective interchain crosslink.” A PEGDA molecule can have only one end reacted and leave a pendant unreacted acrylate, have both ends react into the same backbone/network region and form a loop, or have both ends react into different network regions and form an effective bridge. Only the last category is an unambiguous elastically active crosslink. Even at nearly complete double-bond conversion, loops and finite-chain/topological defects can remain.

For an ideal defect-free fully reacted model, enforce one PEG linker per two branch residues, both linker ends bonded, no methyl-acrylate ordinary residues, and preferably interchain pairing. For realistic conversion, add one-end-reacted/dangling PEGDA and unreacted-vinyl states rather than representing those sites as methyl ester residues.

#### PEGDA is a dense-network limit

Neat PEGDA is not analogous to a linear polymer carrying a small percentage of crosslinks. In an ideal fully converted model, every acrylate-derived backbone repeat is a PEGDA branch endpoint. For 10 modeled polyacrylate backbones of DP 150, this means 1,500 branch residues and 750 PEG bridge bodies, whereas a 120-crosslinker model uses only 240 branch endpoints. PEGDA therefore exercises 100% branch-site occupancy rather than sparse residue replacement.

The effective crosslink density remains lower than this chemical upper bound because one-end-reacted molecules, loops, dangling structures, unreacted acrylates, and finite clusters do not all contribute elastically. It also depends strongly on PEGDA molecular weight/spacer length: shorter PEG spacers place more potential bridges per mass and volume, while longer PEG spacers increase the distance between network connections.

For workflow development, PEGDA should be treated as a dense-network stress test. The builder needs branch-capable start/normal/end states, complete or conversion-controlled branch occupancy, explicit fully reacted versus dangling linker states, loop statistics, and topology-aware construction. Pairing every endpoint only between different prebuilt chains would create an idealized upper-bound network and could overstate real effective connectivity.

#### Present applicability boundary

PEGDA should not be used as the next pass/fail benchmark for the current program. The present mainline is most appropriate when a chemically meaningful linear-chain scaffold can be built first, only a minority or moderate fraction of its residues is converted to a three-port post-reaction branch state, and a fixed two-ended linker or direct bond joins selected sites. Direct-C-C PE, the validated PS-DVB construction, and PMMA/PHEMA with a modest EGDMA fraction fit this abstraction substantially better.

The current program constructs a target post-reaction graph; it does not reproduce radical polymerization kinetics. PS-DVB and methacrylate/EGDMA models are therefore valid as prescribed post-cure topology models when their crosslink density and defect assumptions are stated. PEGDA should return later as a deliberate dense-network extension after branch-capable terminal states, high-occupancy construction, dangling/unreacted states, loop controls, and dense-network cleanup have been implemented.

### PMMA-EGDMA modest-content mainline test (2026-07-26)

The next sparse-crosslink benchmark is PMMA crosslinked by a modest amount of EGDMA. The production graph decomposition is:

```text
normal_repeat_residue = [*:1]CC(C)(C(=O)OC)[*:2]
branching_residue     = [*:1]CC(C)(C(=O)O[*:2])[*:3]
crosslinker           = [*:1]CC[*:2]
CU_charge             = 0
starting_cap          = H
resp_cap              = CH3
ending_cap            = H
crosslinker_charge    = 0
```

This decomposition cuts EGDMA at each ester `O-CH2` bond. After two branch-to-linker special bonds are formed, the retained graph is `PMMA-C(=O)-O-CH2-CH2-O-C(=O)-PMMA`. It is chemically identical to the earlier decomposition with a branch carbonyl port and an `O-CH2-CH2-O` linker, but it is preferable for GROMACS residue generation because every carbonyl-center improper remains wholly inside its branch residue. The special bonds are ordinary ester `O-CH2` bonds, and no carbonyl improper has to span a residue boundary.

The initial auditable smoke system is 4 chains with DP 20 and 4 EGDMA bridges. This uses 8 branch endpoints out of 80 PMMA repeat sites (10% endpoint conversion), equivalent to 72 MMA and 4 EGDMA precursor molecules and 5.263 mol% EGDMA by precursor count. Sites are selected symmetrically at repeat indices 2 and 17, with every bridge joining different chains. The intended next-size check is 10 chains with DP 50 and 25 EGDMA bridges at the same endpoint fraction.

Because “degree of crosslinking” is ambiguous, reports must retain all relevant denominators. For this smoke model the primary declaration is **10% branch-site conversion / 5.263 mol% EGDMA**. Equivalent measures are 5 EGDMA bridges per 100 backbone repeats, two crosslink endpoints per chain on average, and about 9.91 wt% EGDMA on an ideal precursor-mass basis (MMA 100.12 and EGDMA 198.22 g/mol). Every represented EGDMA has both methacrylate ends reacted, so its modeled functional conversion is 100%; this is distinct from its modest concentration in the formulation.

The mainline was refactored so residue names, atom counts, backbone ports, special-bond endpoints, endpoint valences, target filenames, chain count, DP, and crosslink count are derived from the chemical package and packing audit rather than hard-coded for the earlier three-CU example. The PMMA package resolves to residue states `CRS/CRN/CRE/CRB/XLK` with atom counts `16/15/16/11/6`; its backbone connection is `C02 -> +C01`, and each crosslink is `CRB:O02 - XLK:CX1/CX2`.

Foyer atom typing completed for all atoms in both representative environments: 47/47 atoms in the ordinary start-normal-end model and 92/92 atoms in the crosslinked model. The package generated four explicit RESP models for start, normal, end, and crosslinked states. ORCA execution requires the host OpenMPI module on this machine (`module load OpenMPI/4.1.6-GCC-13.2.0`); failed attempts without a compatible MPI runtime are retained as audit files rather than hidden.

This is a post-reaction topology model, not a simulation of free-radical curing kinetics. The reported EGDMA content, selected-site policy, absence/presence of loops, and interchain-only assumption must remain explicit model inputs and audit fields.

#### End-to-end PMMA smoke result

All four ORCA 6.1.1 jobs terminated normally, converged their geometries, completed frequency calculations with no significant imaginary frequencies, and produced RESP tables. Deterministic projection onto graph-equivalence and net-charge constraints gave a maximum residual of `1.11e-15 e`. Three-decimal rounding preserved every required charge total and equivalence class. The two crosslinked branch residues need not each be neutral: the fitted retained values are `-0.203`, `-0.203`, and `+0.406 e` for branch A, branch B, and the ethylene linker, summing to the requested crosslinked-body charge of zero.

The generated force field contains one carbonyl-planarity improper in each `CRS`, `CRN`, `CRE`, and `CRB`, none in `XLK`, and 80 explicit impropers in the 4x20 target. A controlled full-topology test subsequently established that the original `opls_465/opls_466` bonded classes `C_2/O_2` are internally consistent with the supplied OPLS-AA bonded table and pass `grompp` unchanged. The earlier 36 missing lookups were introduced by a temporary one-sided `O_2 -> O` override, not by the source force field. The corrected generator preserves `C_2/O_2` and audits them without mutation. The minimal model passes with 2/2 special bonds and the full target passes with 8/8, zero missing/unexpected branch-linker bonds, matching 1200-atom topology/coordinates, and no missing bonded parameters.

The initial packed target had four bond failures, 168 severe angle failures, no rings/piercings, and valid carbonyl planarity. One InterMol-backed, 8-rank LAMMPS soft round reduced the bond failures to zero with maximum bond-length deviation `0.0479 A`. The inherited membrane `z_safe` operation contracted the LAMMPS box from `3.2443` to `1.5440 nm`; simply restoring the larger box destroys bonded-image relationships across z. The mainline adapter now unwraps z images by traversing the topology bond graph in the contracted box, then restores at least the original box and translates the connected structure. The restored structure has maximum bonded distance `0.15769 nm` and passes GROMACS `grompp` without `-maxwarn`.

After restoring the native `C_2/O_2` classes, final unconstrained GROMACS L-BFGS used one GPU and eight CPU threads and reached `Fmax=86.961395 kJ mol-1 nm-1`, below the optimization target of 100. Final QC passed with `missing_params=0`, `bond_fail=0`, `piercing=0`, `angle_missing=0`, `angle_warn=0`, `angle_fail=0`, and `planarity_fail=0`; maximum angle deviation was `15.607 deg`, and maximum carbonyl out-of-plane displacement was `0.08625 A`. The final structure is `runs/pmma_egdma_modest_20260726/package/target_4x20_x4/final_lbfgs.gro`.

On this machine, `module load LAMMPS` currently exposes a binary that cannot load `libfcs4fortran.so.0` because its configured ScaFaCoS directory is absent. The successful run used the existing conda LAMMPS 2025.07.22 binary with its matching MPICH 5.0.1 launcher and explicit library paths. Mainline cleanup now accepts separate `--lammps` and `--mpiexec` arguments so this runtime choice is explicit and reproducible rather than inferred from `PATH`.

#### Scope of mainline code changes

The PMMA work made substantial but bounded changes to the reusable mainline. It did not replace one monolithic “main script.” A new graph-derived schema module was added, and the existing RESP, force-field, builder, topology, cleanup, and CLI modules were generalized to remove assumptions specific to the earlier three-CU 10x50x100 case. Runtime fixes added a non-mutating ester bonded-class consistency audit, explicit LAMMPS/MPI executable arguments, and topology-guided bonded-image restoration after the slab-oriented LAMMPS box adjustment. Regression tests were added for these interfaces and transformations. Historical dated workflows, the validated 50/50 cleanup implementation, and their result folders were not overwritten; the mainline imports or wraps their proven cleanup logic, while all PMMA artifacts remain under the new PMMA run directory.

#### Meaning of “generalized beyond the fixed three-CU 10x50x100 system”

The earlier copolymer implementation assumed one specific input shape: every CRU contained exactly three ordered constitutional units; CU index 2 was replaced by a fixed branch state; residue states had fixed atom counts (`CRS/CRN/CRE/CRB/XLK = 30/29/30/27/16`); fixed atom names represented backbone and crosslink ports; and the target always contained 10 chains, 50 CRUs per chain, and 100 crosslinkers. Those assumptions appeared in downstream RESP, RTP, structure-building, topology-QC, and cleanup paths even when the initial chemical-input parser accepted other molecules.

The generalized code now loads a `workflow_schema.json` derived from each chemical package. RESP processing obtains the required state names and representative fragments from that schema instead of assuming the old atom inventories. Force-field generation reads each state’s actual atoms, backbone bonds, crosslink endpoints, charges, and graph-detected impropers. The builder accepts `--chains`, `--dp`, and `--crosslinks`, builds the residue sequence appropriate to the supplied CRU, and records expected composition dynamically. Topology generation uses the package’s endpoint atoms, expected valences, atom counts, target directory, and expected number of special bonds. Cleanup reads the generated target and topology audits instead of opening a fixed 10x50x100 path, while retaining the validated QC/repair/soft/EM controller.

For example, the old three-CU package still resolves to atom counts `30/29/30/27/16` and backbone `C22 -> +C01`, whereas PMMA resolves to `16/15/16/11/6`, backbone `C02 -> +C01`, and special bonds `CRB:O02 -> XLK:CX1/CX2`. The same downstream commands can therefore operate on both schemas. “Generalized” does not mean arbitrary polymer chemistry is now guaranteed: unsupported reaction states, functionality above the current two-ended-linker abstraction, missing OPLS parameters, stereochemical policies, and dense-network curing still require explicit implementation and validation.

#### Meaning of PMMA ester bonded-class handling

GROMACS distinguishes the atom-type name used for nonbonded parameters from the bonded-type/class used to look up bond, angle, and dihedral parameters. Foyer correctly assigns the PMMA ester carbonyl atoms as `opls_465` (carbonyl C) and `opls_466` (carbonyl O). Both the local 10Q5 force field and the unmodified GROMACS 2024.4 OPLS-AA force field define their bonded lookup classes as `C_2` and `O_2`, and their bonded tables contain the corresponding ester terms. Restoring `C_2/O_2` in the complete 4x20x4 PMMA topology made `grompp` pass with no missing parameters. The earlier 36 missing lookups came from an experimental one-sided `O_2 -> O` change, which generated unmatched mixed-class interactions such as `C_2-O`.

The corrected mainline therefore makes no bonded-class substitution. It checks that the copied rows remain `opls_465 C_2` and `opls_466 O_2`, leaves `ffnonbonded.itp` byte-for-byte unchanged, writes `bonded_class_consistency_audit.json`, and uses complete-topology `grompp` as the final parameter gate. A paired `C_2/O_2 -> C/O` mapping can also find generic entries, but it is unnecessary and could select a different parameter family; preserving the force field's native classes is the scientifically defensible behavior.

#### 2026-07-26 correction: are `C_2` and `O_2` confusing?

No. They are bonded lookup classes, not ambiguous chemical guesses and not RESP atom labels. `opls_465` and `opls_466` remain the atom-type identities used by the RTP and nonbonded table; `C_2` and `O_2` direct GROMACS to the carbonyl-specific bonded parameter rows. The implementation error was treating these standard class names as a mismatch. This correction is now encoded in the generator, its regression test, and the PMMA runtime audit.

#### Upstream Foyer OPLS-AA XML review before further implementation

The current upstream file at `https://github.com/mosdef-hub/foyer/blob/main/foyer/forcefields/xml/oplsaa.xml` confirms the native class assignments directly. It defines `opls_465` as `class="C_2"` with SMARTS `[C;X3]([O;X1])([O;X2])` and description `C in C=O in ester`; `opls_466` is `class="O_2"` with a SMARTS tied specifically to an `opls_465` carbonyl carbon and `opls_467` ester oxygen; `opls_467` is class `OS`. The XML therefore supports preserving `C_2/O_2`, not mapping them to generic `C/O`.

The upstream bonded terms also agree numerically with the local `20260702/10Q5.ff/ffbonded.itp` for the PMMA ester environment. Examples include `C_2-CT` (`0.1522 nm`, `265265.6`), `C_2-O_2` (`0.1229 nm`, `476976.0`), `C_2-OS` (`0.1327 nm`, `179075.2`), `CT-C_2-O_2` (`120.4 deg`, `669.44`), `O_2-C_2-OS` (`123.4 deg`, `694.544`), `OS-C_2-CT` (`111.4 deg`, `677.808`), and the ester RB torsions such as `CT-OS-C_2-O_2` and `CT-C_2-OS-CT`. This is stronger evidence than relying on `grompp` alone because it verifies semantic provenance as well as lookup completeness.

The upstream XML also carries original OPLS nonbonded charges (`opls_465=+0.51`, `opls_466=-0.43`, `opls_467=-0.33`). In xpoly these must remain distinguished from the user-requested constrained RESP charges: Foyer supplies atom-type identity and OPLS Lennard-Jones/bonded parameters, while the RTP charge column is intentionally replaced by the audited RESP result.

A direct search of the current upstream XML found an `RBTorsionForce` section but no explicit `<Improper>` entries. Therefore the generated carbonyl-planarity improper in the current GROMACS RTP is not demonstrated to be Foyer-derived. It is a separate GROMACS/10Q5 modeling policy and needs its own parameter provenance and validation before being called production-ready.

No implementation change is being made at this discussion stage. The main architectural choice still to settle is whether Foyer should remain an atom-typing authority followed by an audited local GROMACS parameter table, or whether the workflow should translate the pinned Foyer XML itself into GROMACS parameters. The former is simpler and already matches the tested ester terms; the latter offers a cleaner single source of truth but requires careful conversion tests for units, RB torsion conventions, precedence, combination rules, 1-4 scaling, and impropers. In either case, a release or commit hash should be pinned instead of silently tracking the mutable `main` branch.

#### Meaning of an explicit force-field overlay

An overlay is a small, separately maintained force-field layer applied on top of a pinned base force field. It may add a new atom type or a missing bond, angle, proper torsion, or improper term needed by the post-reaction topology. It must not duplicate or silently replace a valid base term merely because its class name looks unfamiliar. For example, PMMA ester interactions based on `C_2/O_2/OS/CT` already exist in upstream Foyer and local 10Q5, so they are base-force-field terms and require no overlay. A genuinely novel branch-linker interaction created by crosslinking would need an overlay only if its exact or permitted wildcard bonded-class tuple cannot be resolved by the pinned base parameter set.

“Genuinely absent” must be established from the active post-reaction topology, not guessed from the input SMILES. The workflow should enumerate every active bonded-class tuple after atom typing and special-bond creation, search the pinned base parameter set using its real precedence and wildcard rules, and classify each tuple as uniquely resolved, ambiguous, or missing. Only the missing category is eligible for supplementation. An ambiguous match is a parameter-selection problem, not permission to add an arbitrary term.

Every overlay entry needs separate provenance: interaction category and ordered class tuple; functional form; numerical values and units; base-force-field version or commit searched; evidence that the term was absent; literature, quantum calculation, analogy, or fitting source; any unit or functional-form conversion; scope and precedence; and validation evidence. Overriding an existing base entry should be prohibited by default and, when scientifically intentional, recorded as an explicit override rather than disguised as an addition.

The generated carbonyl-planarity improper illustrates the distinction. Because the inspected Foyer XML contains no explicit improper section, retaining that improper could be a legitimate xpoly/GROMACS overlay, but only after its source, force constant, atom ordering, functional form, and validation are documented. Passing `grompp` proves syntactic and lookup completeness; it does not by itself establish that such an added parameter is scientifically appropriate.

#### Overlay transparency and force-field suitability policy

Overlays may make a topology runnable, but they must never make the base force field appear more complete than it was. The workflow should preserve an immutable pre-overlay report listing every atom that could not be typed and every active bond, angle, proper, or improper tuple that could not be resolved by the pinned base force field. Applying an overlay creates a second audit that states exactly which missing items it supplied, their provenance and validation level, followed by a post-overlay report of anything still unresolved.

The run-level summary should distinguish at least four states: `native`, when the pinned base force field resolves everything; `extended_validated`, when documented and validated overlay entries are used; `extended_provisional`, when an overlay makes the system runnable but scientific validation is incomplete; and `unresolved`, when missing or ambiguous assignments remain. `grompp` success must not promote a provisional extension to a native or validated result.

For atom-typing gaps, the report should include atom and residue identifiers, element, bonding environment or canonical local SMARTS, the base rules searched, and the overlay type selected. For bonded-parameter gaps, it should include interaction category, ordered atom-type and bonded-class tuples, occurrence count, representative topology atom identifiers, base search result, wildcard/precedence analysis, and the overlay entry used. Existing base parameters overridden intentionally must be reported separately from additions and prohibited by default.

The command-line summary and machine-readable JSON/CSV should expose both native coverage and overlay dependence. A user should be able to decide that OPLS-AA is unsuitable and rerun atom typing and parameterization under GAFF2, CHARMM/CGenFF, or another force field. Such a switch is a complete force-field change, not a substitution of a few missing constants: atom types, bonded and nonbonded parameters, combination and 1-4 rules, and the compatible charge methodology must all be regenerated and revalidated. In particular, the current RESP protocol should not automatically be assumed compatible with every alternative force field.

Decision accepted by the user: this transparent overlay and force-field suitability policy is now a mainline design requirement. Implementation is intentionally deferred until the remaining force-field design questions have been discussed.

#### 2026-07-26 implementation of transparent overlay reporting

After user approval, the policy was implemented in the mainline without adding any automatic parameter fallback. A shared `forcefield_suitability.py` module now writes immutable pre-overlay atom-typing and bonded-parameter gap tables, a separate overlay application audit, post-overlay residual-gap tables, base-force-field coverage metadata, and a run-level suitability record. The reports distinguish `native`, `extended_validated`, `extended_provisional`, and `unresolved`; runtime success and production readiness are separate fields.

The chemical-input stage records whether the legacy aryl-ester SMARTS overlay was actually applied. Merely considering the overlay no longer makes a native run appear extended. If the compatibility overlay is required for an old Foyer XML, its `opls_466` definition now preserves the canonical `O_2` bonded class and is explicitly marked provisional. The force-field stage records generated explicit impropers absent from the pinned Foyer XML as provisional bonded-parameter overlays. The topology stage preserves complete `grompp` missing-parameter diagnostic lines in the residual-gap reports and updates template-level overlay occurrence counts to active target-topology counts.

For the real PMMA-EGDMA 4x20x4 package, all 64 projected RTP atoms are assigned by the base Foyer OPLS-AA rules, with zero atom-typing overlay assignments and zero unresolved atoms. The native ester bond, angle, and proper-torsion lookups pass. The only reported extension is `improper_O_C_X_Y`: the pinned Foyer 1.1.0 XML has no explicit improper section, while the generated GROMACS topology activates this carbonyl-planarity macro 80 times. It is therefore reported as a provisional overlay rather than hidden as native coverage. Both minimal and target `grompp` pass with no missing-parameter messages, so the model is `runnable=true`, `status=extended_provisional`, `production_ready=false`, and `post_overlay_unresolved_count=0`.

The overlay audit includes the actual improper parameter rather than only its macro name: GROMACS periodic dihedral function 1, phase `180.0 deg`, force constant `43.93200 kJ/mol`, multiplicity `2`, sourced from the generated force-field copy's `ffbonded.itp` line 2560. Active missing bonded-class tuples or ambiguous parameter matches now also force `status=unresolved`, even if `grompp` happens to select a parameter and complete.

The unchanged construction and cleanup path was rerun after the reporting change. The final PMMA structure passes with `Fmax=78.340218 kJ mol-1 nm-1`, `missing_params=0`, `bond_fail=0`, `piercing=0`, `angle_fail=0`, and `planarity_fail=0`. Nine unit tests, the standalone smoke suite, and protected native regressions pass. A negative-path test verifies that a synthetic `No default Angle types ...` GROMACS error forces status `unresolved` and remains visible in `post_overlay_parameter_gaps.csv`.

#### Candidate systems for the next crosslinked-polymer tests

Future systems should be selected to cover new chemical and topological assumptions rather than accumulating closely related ester networks. The recommended near-term sequence is: PHEMA-EGDMA, polyacrylamide-MBAA, silane-crosslinked PE, and then an epoxy-amine thermoset. More difficult later targets are sulfur-vulcanized polyisoprene/polybutadiene and an ionized covalent hydrogel with explicit counterions and solvent.

PHEMA-EGDMA is the lowest-risk next test. It preserves the already validated bifunctional EGDMA topology while changing the ordinary side chain from methyl ester to hydroxyethyl ester. It tests hydroxyl atom typing, hydrogen-bonding chemistry, RESP equivalence, and hydrated-state preparation without confounding those questions with a new crosslink topology. A candidate CRU is `[*:1]CC(C)(C(=O)OCCO)[*:2]`; the existing EGDMA post-reaction branch/linker decomposition can be reused after independent graph validation.

Polyacrylamide crosslinked by N,N'-methylenebisacrylamide (MBAA) is the highest-value test that still fits the present two-ended abstraction. A candidate ordinary repeat is `[*:1]CC(C(=O)N)[*:2]`; a candidate post-reaction branch is `[*:1]CC(C(=O)[NH][*:2])[*:3]`, and the retained bridge between the two amide nitrogens is `[*:1]C[*:2]`. This tests amide C/N/O typing, N-H charge equivalence, amide planarity and improper policy, and strong hydration. These strings are design candidates, not accepted production inputs, until valence, implicit-hydrogen, and port semantics are checked.

Silane-crosslinked PE should follow as the first deliberate force-field suitability test. The inspected upstream Foyer OPLS-AA XML contains no silicon AtomType definitions, so a final Si-O-Si-containing network should not be made to look natively supported through a silent overlay. This system should exercise the new gap reports and a complete alternative-force-field backend or a separately validated silicon extension. Its grafting, hydrolysis, and condensation chemistry also requires a more explicit final-product definition than direct PE C-C crosslinking.

An epoxy-amine system such as DGEBA with an aliphatic or aromatic amine is the recommended first major topology-generalization target. Published atomistic epoxy models demonstrate its value as a validation class, but it cannot be represented honestly as one fixed bifunctional linker replacement: epoxide opening creates hydroxyl groups, primary amines progress through secondary to tertiary states, and curing functionality exceeds two. It therefore requires a reaction-state machine, functionality tracking, and sequential charge/type updates.

Sulfur-vulcanized polyisoprene or polybutadiene is a later stress test because the bridge is not one fixed fragment. Mono-, di-, and polysulfide bridges, residual unsaturation, allylic reaction sites, stereochemistry, and bridge-length distributions must be explicit inputs or sampled model assumptions. The current Foyer XML has sulfide/disulfide sulfur definitions, but actual active C-Sx-C parameter coverage still needs topology-level auditing.

An ionized poly(acrylic acid)-type covalent hydrogel is valuable only after neutral amide chemistry is stable. It would test nonzero residue charges, counterion insertion, protonation-state input, solvent construction, and electrostatic validation. It should not reuse the current RESP protocol or omit counterions merely to make a neutral dry topology. PEGDA remains a lower priority because a realistic network often derives a large fraction of its repeat units from multifunctional acrylate precursor, which does not exercise the current modest-crosslink replacement model cleanly.

#### Silicon coverage check in GROMACS OPLS-AA

The local GPU-enabled GROMACS installation is version 2024.4 at `/shared/easybuild/software/GROMACS/2024.4-foss-2023b-CUDA-12.4.0`, with its force-field data under `share/gromacs/top/oplsaa.ff`. Direct scans of the installed `ffnonbonded.itp`, `atomtypes.atp`, `ffbonded.itp`, and all other files in that directory found no `Si`, `silicon`, `silane`, or `siloxane` label, no atom-type row with atomic number 14, no mass near the silicon atomic mass of 28.085, and no Si bonded class.

The exact official upstream GROMACS `v2024.4` versions of `ffnonbonded.itp`, `atomtypes.atp`, and `ffbonded.itp` were downloaded read-only from the GROMACS GitLab repository and checked with the same structured tests; they also contain no silicon atom type or bonded parameters. The installed files are not byte-identical to upstream and contain additional local entries, but none adds silicon. Both `20260702/dry_membrane_candidate_source/10Q5.ff` and `20260702/10Q5.ff` were checked separately and likewise contain no atomic-number-14, silicon-mass, textual Si, or Si bonded-class entries.

Conclusion: the current GROMACS OPLS-AA and xpoly 10Q5 parameter sources cannot natively parameterize a silane-crosslinked PE model. This is not merely a missing Si-O-Si torsion: silicon nonbonded atom types and the surrounding Si-C, Si-O, O-Si-O, Si-O-Si, and relevant torsional families are absent. Such a model must be reported `unresolved` under the current OPLS-AA backend unless a complete, separately validated silicon parameter set is selected. A single Si atom-type overlay would be inadequate.

#### Source and classification of current improper parameters

The numerical improper parameters currently used by xpoly come directly from the copied GROMACS OPLS-AA/10Q5 `ffbonded.itp`, not from Foyer and not from values invented by the workflow. `improper_O_C_X_Y` is defined as phase `180.0 deg`, force constant `43.93200 kJ/mol`, multiplicity `2`; `improper_Z_CA_X_Y` is phase `180.0 deg`, force constant `4.60240 kJ/mol`, multiplicity `2`. The same definitions occur in the official upstream GROMACS v2024.4 `oplsaa.ff/ffbonded.itp`. GROMACS documents these as semantic impropers implemented with periodic dihedral function 1 for compatibility.

xpoly's role is different: it recognizes carbonyl or aromatic planar centers from the complete molecular graph, writes the corresponding atom quartet and named macro into the generated RTP, and lets `pdb2gmx` expand the parameter from `ffbonded.itp`. In the PMMA package, each of `CRS`, `CRN`, `CRE`, and `CRB` has one carbonyl assignment; the 4x20x4 target activates `improper_O_C_X_Y` 80 times. Thus parameter provenance and assignment provenance are separate: the number is native GROMACS OPLS-AA, while the decision about which quartet receives it is generated and audited by xpoly.

This evidence suggests that the current `extended_provisional` classification is too conservative if GROMACS OPLS-AA/10Q5 is formally the bonded-parameter authority. Foyer can be the atom-typing authority without being the authority for improper availability. Under that responsibility split, an official GROMACS improper is a native parameter, and xpoly's graph-based assignment is a topology-generation policy requiring validation, not a force-field overlay. A real bonded-parameter overlay should be reported only when the selected GROMACS OPLS-AA table lacks the required interaction. This classification change should be agreed before the reporting code is revised.

#### Full Foyer 1.1.0 versus GROMACS OPLS-AA compatibility audit

The updated project-local Foyer installation was re-identified before this comparison: `.conda_xpoly` contains Foyer 1.1.0, and its `oplsaa.xml` is byte-identical to current `mosdef-hub/foyer` upstream (`SHA-256 c78ccb763cda33e3456a3f8b4ed8a8f0361b10c92c33aa02f2a9abf618c163e4`). The base Conda environment still contains legacy Foyer 0.7.6, but that old copy was not used. A reusable non-mutating checker and complete CSV/JSON audit were added under `tools/audit_foyer_gromacs_oplsaa.py` and `runs/foyer_gromacs_oplsaa_audit_20260726/`.

The exact official GROMACS v2024.4 tables have 813 atom types, all of whose names also occur in Foyer. Foyer has 12 additional suffixed haloalkane types. Across the 813 shared names, 735 mass/charge/sigma/epsilon tuples are exactly equal; 78 differ only in sigma while epsilon is zero in both backends, so their LJ interaction is identically zero. There are no force-bearing nonbonded differences and no element/atomic-number differences. This provides no evidence of an index shift between these two pinned files, but numeric OPLS labels are still implementation identifiers and must never be assumed universal across arbitrary software.

Among 216 shared SMARTS-enabled atom types, five bonded classes differ: `opls_245` is `CT` in Foyer versus `CT_3` in GROMACS; `opls_271` is `C` versus `C_3`; `opls_272` is `O_3` versus `O2`; and the unbonded ion types `opls_401` and `opls_406` use their own names in Foyer versus `Cl-` and `Li+` in GROMACS. The first three are real risks for a hybrid Foyer-typing/GROMACS-parameter backend and must trigger an explicit compatibility decision if active. None of these five or the 12 Foyer-only types occurs in the current audited PE, three-CU, or PMMA-EGDMA typing outputs.

All 300 official GROMACS bond keys occur in Foyer with identical parameters. All 930 official angle keys occur in Foyer; the only raw difference is a duplicate/rounding variant of `CA-CA-I`. All 1046 official unique RB proper-torsion keys occur in Foyer. Three raw differences are duplicate-count changes, and the `CT-OS-P-OS` difference affects only the additive `C0` coefficient, leaving forces identical. Foyer is a bonded-parameter superset with seven additional bond keys, 33 additional angle keys, and 42 additional RB keys; these are not available to GROMACS unless a corresponding extension is supplied.

The global physical rules agree: Foyer geometric LJ mixing and 0.5/0.5 Coulomb/LJ 1-4 scaling match GROMACS `comb-rule=3`, `fudgeQQ=0.5`, and `fudgeLJ=0.5`. Foyer angles were converted from radians to degrees before comparison. The Foyer/OpenMM and GROMACS RB forms use compatible trans-zero conventions. Official GROMACS additionally supplies 49 constraint types and six named improper macros absent from the Foyer XML. This confirms the agreed authority split: Foyer can assign atom types, while the pinned GROMACS table is the authority for bonded parameters and GROMACS-native impropers; RESP remains the charge authority.

The installed GROMACS directory is locally extended: it has 1480 parsed atom types, 667 more than official, and three extra unique RB keys. `20260702/10Q5.ff` has 1875 parsed atom types, 1062 more than official, plus the same three RB additions. Their official 813-type common core remains numerically unchanged. Therefore neither local directory is identical to Foyer OPLS-AA; each is a common native core plus separately provenance-tracked local extensions.

Inspection of the current enforcement path found one remaining mainline gap. Exact Foyer-assigned atom-type names are checked against generated `ffnonbonded.itp`, so the 12 Foyer-only names are already exposed as missing, and final `grompp` catches genuinely absent bonded tuples. But only `opls_465/opls_466` currently receives a dedicated Foyer-versus-GROMACS bonded-class audit. A generated polymer containing `opls_245`, `opls_271`, or `opls_272` could therefore pass the name check and possibly pass `grompp` while using GROMACS classes `CT_3/C_3/O2` instead of Foyer classes `CT/C/O_3`. A future production gate must compare every active assigned type's Foyer class and selected GROMACS bonded class, stopping on disagreement unless a reviewed mapping explicitly approves it. This inspection did not alter the validated production workflow.

#### Selected type/class authority policy

The user selected an explicit backend split. Foyer assigns only the chemical atom-type identity, such as `opls_465`. xpoly then requires an exact matching atom-type name in the selected GROMACS `ffnonbonded.itp`, takes the bonded class from that GROMACS row (`opls_465 -> C_2`), and resolves all bonds, angles, and proper torsions against the selected GROMACS `ffbonded.itp`. RESP remains the RTP charge authority. GROMACS provides native improper constants, while xpoly generates and audits the graph-based improper atom quartets.

This decision changes the interpretation of the five class differences found above. A difference such as Foyer `opls_271 class=C` versus GROMACS `opls_271 bond_type=C_3` is an intentional projection into the selected GROMACS bonded backend, not by itself a failure. The audit must retain both class labels and identify the selected GROMACS source row. Hard failures are a Foyer-assigned atom-type name absent from GROMACS, an element or force-bearing nonbonded inconsistency for a shared name, a missing or ambiguous active GROMACS bonded interaction, or an unresolved generated improper. The 12 Foyer-only suffixed types remain unresolved unless a separately sourced GROMACS extension is supplied; Foyer-only bonded terms are not silently copied into GROMACS.

#### GROMACS description of `opls_245`

In the local GROMACS 2024.4 `oplsaa.ff`, `atomtypes.atp` describes `opls_245` as a carbon on nitrogen in a tertiary `N-CH2R` amide environment, specifically the proline `CD` atom. Its `ffnonbonded.itp` row is `opls_245  CT_3  6  12.01100  -0.050  A  3.50000e-01  2.76144e-01`. Thus `opls_245` is the atom-type identity, `CT_3` is the GROMACS bonded class, 6 is the atomic number, the mass is 12.01100 u, the stock OPLS charge is -0.050 e, sigma is 0.350000 nm, and epsilon is 0.276144 kJ/mol.

The standard proline RTP applies this type as `CD opls_245 -0.050 4`; the final `4` is the RTP charge-group number, not a bonded class or valence. GROMACS therefore resolves interactions involving this atom through `CT_3` entries in `ffbonded.itp`, including `CT-CT_3`, `CT_3-HC`, and `CT_3-N` bonds and their associated angle and proper-torsion families. There is no single standalone bonded parameter attached to `opls_245`; the required parameter depends on the classes of all atoms in each interaction.

Foyer 1.1.0 identifies the same named atom type with SMARTS `[C;X4](C)(H)(H)[N;%opls_239]`, describes it as a secondary carbon attached to tertiary nitrogen (example NMP), and gives the same mass, stock charge, sigma, and epsilon. Foyer labels its class `CT`, whereas GROMACS labels the bonded class `CT_3`. Under the selected xpoly authority policy, Foyer may assign `opls_245`, but xpoly must project that exact name onto the GROMACS row, use `CT_3` for bonded lookup, and replace the stock charge with the constrained RESP value in a generated polymer RTP. Both the Foyer class and chosen GROMACS class must remain visible in the audit.

The Foyer SMARTS and GROMACS prose descriptions are chemically consistent. `[C;X4](C)(H)(H)[N;%opls_239]` requires a tetravalent carbon attached to one carbon, two hydrogens, and an `opls_239` nitrogen, so the atom is the `R-CH2-N` carbon described by GROMACS. Foyer separately defines `opls_239` as an `X3` tertiary amide nitrogen, and GROMACS likewise describes `opls_239` as `N: tertiary amide`. The examples differ only in molecule (`NMP` in Foyer and proline `CD` in GROMACS); both realize the same local atom-typing environment. Their `opls_245` nonbonded values are identical. The `CT` versus `CT_3` class difference is therefore a backend bonded-lookup distinction rather than conflicting chemical definitions.

#### GROMACS description of `opls_271` and `opls_272`

GROMACS `atomtypes.atp` describes `opls_271` as the carbon in a `COO-` carboxylate and `opls_272` as an oxygen in a `COO-` carboxylate, including a peptide C terminus. Their `ffnonbonded.itp` rows are `opls_271 C_3 6 12.01100 0.700 A 0.375 0.43932` and `opls_272 O2 8 15.99940 -0.800 A 0.296 0.87864`. Therefore their exact atom-type identities are `opls_271` and `opls_272`, while their GROMACS bonded classes are respectively `C_3` and `O2`. In this table `C_3` is a carboxylate-carbon class and must not be misread as an sp3-hybridization declaration.

GROMACS applies these types to both acidic side-chain carboxylates and deprotonated peptide termini. In ASP, `CG` is `opls_271` and both `OD1` and `OD2` are `opls_272`; in GLU, the corresponding atoms are `CD`, `OE1`, and `OE2`. The C-terminal database likewise replaces the terminal carbon with `opls_271` and both oxygens with `opls_272`. The two oxygens are deliberately equivalent under the resonance-symmetric carboxylate model, rather than being represented as distinct carbonyl and singly bonded oxygen types.

The GROMACS bonded backend contains a `C_3-O2` equilibrium bond of 0.12500 nm with force constant 548940.8 kJ mol-1 nm-2, `O2-C_3-O2` equilibrium angle 126.0 degrees with force constant 669.440 kJ mol-1 rad-2, and substituent-`C_3-O2` angles of 117.0 degrees with force constant 585.760 kJ mol-1 rad-2 for relevant substituent classes. Carboxylate proper torsions use `C_3`/`O2` class combinations, and residue definitions add `improper_O_C_X_Y` to maintain planarity; the installed macro is phase 180 degrees, force constant 43.93200 kJ/mol, multiplicity 2.

Foyer defines `opls_271` with SMARTS `[C;X3]([O;X1])([O;X1])`, class `C`, and description `acetate C in COO-`; it defines `opls_272` as `[O;X1]([C;%opls_271])`, class `O_3`, and description `O- in acetate group COO-`. These chemical definitions and all mass, charge, sigma, and epsilon values match GROMACS. Only the bonded-class labels differ: Foyer `C/O_3` versus GROMACS `C_3/O2`. Under the selected xpoly policy, Foyer assigns the exact `opls_271`/`opls_272` identities and GROMACS `C_3`/`O2` must be used for all bonded lookups, with the class projection recorded in the audit.

The user explicitly confirmed these definitions against the current upstream `mosdef-hub/foyer` `oplsaa.xml`. The agreement is substantive rather than merely based on matching numeric names: both sources identify `opls_271` as the trigonal carbon joined to two terminal carboxylate oxygens and `opls_272` as either equivalent terminal oxygen attached to that carbon. The differing class strings remain an intentional backend mapping and do not indicate incompatible chemistry.

#### Namespaced atom-type and bonded-class records

The discussion identified software-specific naming as a general interoperability risk. An exact atom-type identity, a typing-engine class, and a simulation backend's bonded class must be stored as separate namespaced fields rather than treated as one portable label. For example, the record for the same carboxylate carbon is `foyer.atom_type=opls_271`, `foyer.class=C`, `gromacs.atom_type=opls_271`, and `gromacs.bonded_class=C_3`; for its oxygen, the corresponding classes are `O_3` and `O2`. Likewise, `opls_245` maps from Foyer class `CT` to GROMACS class `CT_3`.

The workflow must pin the force-field family, source file, software/version, and preferably source checksum. Cross-software compatibility must be established by an explicit audited mapping supported by chemical perception, element/mass, charge and Lennard-Jones values, not by class-name equality or numeric suffix alone. GROMACS bonded lookup must use only its own selected bonded classes; Foyer classes remain typing provenance and must not be passed directly into `ffbonded.itp`. Missing or ambiguous mappings must stop production topology generation rather than be guessed.

#### Implementation of the Foyer-to-GROMACS authority chain

The mainline now implements the selected chain in `xpoly_mainline/forcefield_mapping.py`: Foyer supplies the exact `opls_###` identity; that exact name must resolve to one non-conflicting row in the copied GROMACS `ffnonbonded.itp`; the bonded class in that GROMACS row is selected; and GROMACS resolves bonds, angles, and proper torsions from its own `ffbonded.itp`, with final active coverage checked by `grompp`. RESP charges remain independent and are written into generated RTP residues instead of the stock atom-type charges. Neither the Foyer XML nor source GROMACS/10Q5 files are modified.

Every active type is now written to `foyer_gromacs_type_mapping_audit.json` and `.csv`, including Foyer class, SMARTS, description, element, mass and nonbonded tuple; exact GROMACS atom type, bonded class, atomic number and nonbonded tuple; source line numbers; source-file checksums; active residue/atom occurrences; warnings and hard failures. Missing exact names, conflicting duplicate GROMACS rows, duplicate/missing Foyer definitions, element or mass conflicts, stock-charge conflicts, epsilon conflicts, and force-bearing sigma conflicts are unresolved. A sigma difference is accepted but explicitly warned only when epsilon is zero in both sources, because that sigma cannot contribute an LJ force.

This resolver is enforced by both `copolymer_forcefield.py` and `pe_aromatic_forcefield.py`. Their merged residue tables now preserve `foyer_atom_type`, `foyer_class`, `gromacs_atom_type`, and `gromacs_bonded_class` as separate fields. The former ester-only `opls_465/opls_466` consistency helper was removed so one general policy covers all active atom types. `copolymer_topology.py` also uses the strict GROMACS-row resolver when constructing active bonded-parameter provenance; it no longer silently overwrites a duplicate type row while building the class table.

Focused tests cover the real class projections `opls_245: CT -> CT_3`, `opls_271: C -> C_3`, and `opls_272: O_3 -> O2`, as well as missing rows, conflicting duplicates, and the zero-epsilon sigma exception. The complete pytest suite passed (`12 passed`), and the broader CLI smoke suite passed. A copied PMMA-EGDMA package regenerated successfully with 64 active RTP atoms, 12 unique exact mappings, zero unresolved mappings, and no class projection differences among its active types. Its real GROMACS topology test also passed with 38 unique typed interactions, 6560 active bonded interactions, no missing class tuple, no ambiguous match, and successful `grompp`. A copied PE-aromatic package independently regenerated with 52 active RTP atoms, six exact mappings, and zero unresolved mappings. These validation runs were performed in `/tmp`; prior validated run directories were not overwritten.

#### Recommended next crosslinked-polymer test ladder

The next systems should add orthogonal chemistry rather than only another neutral hydrocarbon network. PHEMA crosslinked with EGDMA is the recommended low-risk reuse test after PMMA-EGDMA: it retains the validated methacrylate/EGDMA reaction topology while adding terminal hydroxyl typing, hydrogen-bonding atoms, hydroxyl RESP equivalence, and hydrated-network preparation. It is useful as a regression and debugging step, but success alone would not demonstrate broad topology generality because its crosslink architecture is very close to PMMA-EGDMA.

Polyacrylamide crosslinked with N,N'-methylenebisacrylamide (MBAA/BIS) is the recommended next substantive milestone. It is a well-established radical-copolymerized network and adds primary amide carbonyl, nitrogen and N-H environments, amide planarity, new charge-equivalence groups, and an amide-containing bifunctional crosslinker while remaining neutral. PNIPAM-BIS can follow as a more substituted amide network and has published all-atom network-subunit simulations suitable for eventual structural and solvation comparison.

Poly(N-vinyl-2-pyrrolidone) crosslinked with MBAA is recommended as a deliberate `opls_245` interoperability test. Its tertiary lactam environment is expected to exercise tertiary-amide nitrogen and adjacent N-CH2 atom types, so the new `opls_245: Foyer CT -> GROMACS CT_3` projection can be tested in an actual generated topology rather than only a unit fixture. Exact assigned types must still be determined from the complete post-reaction graph rather than assumed from this expectation.

Poly(acrylic acid) crosslinked with MBAA should first be tested in a fully protonated neutral state, followed by a separately defined partially or fully neutralized sodium/polyacrylate state. The ionic state is the deliberate `opls_271/opls_272` test and must include explicit sodium counterions, user-specified protonation fraction, nonzero residue charges, and a charge-neutrality audit. Neutral PAA and sodium polyacrylate are different chemical models and must not be interchanged by silently changing RESP charges.

For each chemistry, validation should proceed from an isolated post-reaction fragment and capped RESP models, through complete Foyer-to-GROMACS mapping and minimal `pdb2gmx/grompp`, then a small network cleanup test, and only afterward a larger network. Crosslink density should be reported both as crosslinker mole fraction and reacted-site fraction because one bifunctional crosslinker consumes two branch sites. Initial low/medium/high ladders should be chosen from chemistry-specific experimental formulations rather than reusing the PE/PS count of 120.

PVA-glutaraldehyde is a useful later reaction-transformation test because acetal formation changes hydroxyl states and creates a condensation product. Epoxy-amine curing and sulfur vulcanization remain later architecture tests: they require reaction-state tracking, functionality greater than two or variable bridge composition and should not be forced into the present fixed bifunctional replacement abstraction.

#### Recommended PHEMA-EGDMA chemical input

For PHEMA crosslinked by EGDMA, the workflow should treat EGDMA as a radical-copolymerized bifunctional methacrylate crosslinker, not as a reagent that connects two pre-existing PHEMA hydroxyl side chains. The ordinary HEMA repeat is the methacrylate backbone repeat with a hydroxyethyl ester side chain:

```bash
--CRU '[*:1]CC(C)(C(=O)OCCO)[*:2]'
```

Here ports `[*:1]` and `[*:2]` are the previous and next backbone connections. The terminal `O` in `C(=O)OCCO` is the hydroxyl oxygen. This repeat is neutral, so `--CU_charge 0` is appropriate for the first test.

The EGDMA-derived crosslinked state should be represented as two methacrylate half-units joined through the ethylene glycol diester spacer. Under the current `branching_residue + crosslinker` abstraction, the branch residue keeps the methacrylate backbone and exposes the carbonyl-side connection port:

```bash
--branching_residue '[*:1]CC(C)(C(=O)[*:3])[*:2]'
--branching_index 0
--crosslinker '[*:1]OCCO[*:2]'
```

The intended assembled crosslinked fragment is:

```text
chain A -CH2-C(CH3)(C(=O)-O-CH2-CH2-O-C(=O)-C(CH3)(-CH2- chain B)
```

Equivalently, each EGDMA molecule contributes two methacrylate branch units and one central `-O-CH2-CH2-O-` spacer. The crosslinker fragment is neutral, so `--crosslinker_charge 0` is appropriate. The first recommended caps remain:

```bash
--starting_cap H --resp_cap CH3 --ending_cap H
```

A compact first command-line design for the chemistry part is therefore:

```bash
--CRU '[*:1]CC(C)(C(=O)OCCO)[*:2]' \
--branching_residue '[*:1]CC(C)(C(=O)[*:3])[*:2]' \
--branching_index 0 \
--crosslinker '[*:1]OCCO[*:2]' \
--CU_charge 0 \
--starting_cap H \
--resp_cap CH3 \
--ending_cap H \
--crosslinker_charge 0
```

The first PHEMA-EGDMA test should use a modest EGDMA count, because the reacted-site fraction is twice the number of bifunctional crosslinkers divided by the total number of backbone repeat sites. For example, 10 chains with DP 150 and 60 EGDMA crosslinkers means 120 EGDMA-derived branch sites among 1500 backbone sites, i.e. about 8 percent reacted sites. This is already a meaningful topology and cleanup test; 120 EGDMA crosslinkers would be a much more highly crosslinked stress test.

#### Current CLI support for network size

The user asked whether the current program can already let users specify the number of chains, the DP of each chain, and the number of crosslinkers. The current mainline supports this in the `copolymer-build` stage, using the actual CLI names `--chains`, `--dp`, and `--crosslinks`:

```bash
python -m xpoly_mainline.cli copolymer-build \
  --package-dir <package_dir> \
  --chains 10 \
  --dp 150 \
  --crosslinks 60
```

This is separate from the chemistry-definition stage (`copolymer-input`). `--dp` is interpreted as the number of CRUs per chain for the copolymer builder; for a one-CU homopolymer-style package it is effectively the number of repeat units per chain. The builder records derived composition fields such as total CRUs, branch endpoint fraction, crosslink count, selected endpoints per chain, and expected residue counts. The current balanced selector imposes additional constraints: the chain count must be even and at least two, `2 * crosslink_count` must be divisible by `chain_count`, each chain must contain at least five CRUs, and selected branch endpoints must fit outside the two-residue terminal margins.

#### PHEMA-EGDMA goal file

The user requested a `/goal`-mode target for the PHEMA-EGDMA test. A new top-level file `goal_20260726_0.md` was created. It defines PHEMA-EGDMA as a radical-copolymerized methacrylate network, uses the chemistry input `--CRU '[*:1]CC(C)(C(=O)OCCO)[*:2]'`, `--branching-residue '[*:1]CC(C)(C(=O)[*:3])[*:2]'`, and `--crosslinker '[*:1]OCCO[*:2]'`, and separates the chemistry package stage from the network-size stage.

The mandatory modest target is 10 chains, DP 150, and 60 EGDMA crosslinkers, corresponding to 120 reacted branch endpoints among 1500 repeat sites, or about 8 percent reacted-site fraction. The goal requires real RESP/ORCA execution, Foyer atom typing, exact Foyer-to-GROMACS atom-type mapping, RTP/specbond/topology generation, parameter-completeness checks, raw structure generation, mainline cleanup, and final QC. A 120-crosslinker version is recorded as an optional stress target after the modest case passes.

#### 2026-07-26 PHEMA-EGDMA RESP Backend, Cleanup Environment, And Completion Evidence

During the PHEMA-EGDMA modest run, Multiwfn was discussed as the traditional RESP
fitting backend rather than as a structure-building or MD-cleanup dependency.
The current mainline preferentially uses ORCA 6 native RESP output and then
applies audited charge constraints and equivalence projection in Python. In this
mode, Multiwfn is still useful as a possible fallback or independent audit route,
but it is not required for the PHEMA-EGDMA run because ORCA native RESP produced
complete charge tables for all four capped models.

The PHEMA-EGDMA modest target used 10 chains, DP 150, and 60 EGDMA crosslinkers.
The chemistry package, Foyer typing, ORCA/RESP charge fitting, force-field/RTP
generation, topology construction, and cleanup stages all completed. The final
cleanup acceptance metrics were:

- `Fmax = 95.981201`
- `missing_params = 0`
- `bond_fail_count = 0`
- `piercing_count = 0`
- `angle_fail_count = 0`
- `planarity_failure_count = 0`

The system EasyBuild LAMMPS module could not be used directly because the
referenced ScaFaCoS installation directory was empty and the LAMMPS executable
could not find `libfcs4fortran.so.0`. The successful cleanup used conda LAMMPS
with conda MPICH outside the sandbox, while final GROMACS L-BFGS EM used one GPU
for nonbonded work and 8 OpenMP threads. The run-specific completion evidence was
written to:

- `runs/phema_egdma_modest_20260726/package/goal_20260726_0_completion_audit.json`
- `runs/phema_egdma_modest_20260726/package/goal_20260726_0_completion_audit.csv`
- `runs/phema_egdma_modest_20260726/package/goal_20260726_0_completion_audit.md`

The affected Python regression tests were run with:

```bash
PYTHONPATH=xpoly_mainline_20260718 .conda_xpoly/bin/python -m pytest -q xpoly_mainline_20260718/tests
```

and passed with `13 passed`.

#### 2026-07-26 How ORCA RESP Charges Are Converted Into RTP Charges

The current workflow obtains charges from ORCA by using ORCA 6 native RESP
output, not by reading Mulliken, Loewdin, or force-field stock charges. Each
capped RESP model is optimized with ORCA input generated from the chemical graph,
using the current template:

```text
! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF
%resp
  RESPPENALTY HYPERBOLIC
  RESPWA 0.0005
  RESPWB 0.1
end
```

After ORCA terminates normally, the Python workflow parses the final complete
`RESP CHARGES` table from the ORCA `.out` file and maps the charge rows back to
the graph atom ids in the same atom order used to write the ORCA input. These
raw ORCA RESP charges are then projected onto explicit linear constraints:

- equal-charge constraints from `resp_equivalent_atoms.json`;
- retained-fragment net charge from `resp_charge_constraints.json`;
- total model net charge, including caps.

The projection is a minimum-L2 correction, so it changes the ORCA RESP charges
as little as possible while exactly satisfying the constraints. The constrained
charges are then rounded to three decimals for GROMACS `.rtp` writing while
preserving equivalent-atom groups and the target retained-fragment charge. The
audit outputs are `raw_orca_resp_charges.json`, `constrained_resp_charges.json`,
`rounded_residue_resp_charges.json`, `residue_charge_table.csv`, and
`resp_fit_audit.json`.

#### 2026-07-26 PAM-MBAA Next-Test Goal

After the PHEMA-EGDMA modest workflow passed, the next recommended chemistry
test is polyacrylamide crosslinked with N,N'-methylenebisacrylamide
(PAM-MBAA/BIS). This adds amide carbonyls, amide nitrogens, N-H atoms, and
amide planarity while remaining neutral and still fitting the current
bifunctional crosslinker abstraction.

The planned chemistry input is:

```bash
--name PAM_MBAA_MODEST \
--CRU '[*:1]CC(C(=O)N)[*:2]' \
--branching-residue '[*:1]CC(C(=O)[*:3])[*:2]' \
--branching-index 0 \
--crosslinker '[*:1]NCN[*:2]' \
--CU-charge 0 \
--starting-cap H \
--resp-cap CH3 \
--ending-cap H \
--crosslinker-charge 0
```

The chemical interpretation is radical copolymerization rather than
post-polymerization coupling of two existing amide nitrogens. The assembled
crosslinked product should contain two acrylamide-derived branch units connected
through a `-NH-CH2-NH-` MBAA bridge:

```text
chain A -CH2-CH(C(=O)-NH-CH2-NH-C(=O)-CH(-CH2- chain B))
```

A new goal file was written as `goal_20260726_1.md`. It keeps the same mandatory
success standards as PHEMA-EGDMA: real ORCA/RESP, Foyer typing,
Foyer-to-GROMACS force-field mapping, RTP/specbond/topology generation,
cleanup, final QC, regression checks, and completion audit files.

Early execution exposed a chemical typo in the initially proposed crosslinker
string: `[*:1]NCCN[*:2]` represents an ethylene diamide bridge
`-NH-CH2-CH2-NH-`, not MBAA. The goal and planned input were corrected to
`[*:1]NCN[*:2]`, matching `-NH-CH2-NH-`.

Correction to the tested-system summary: crosslinked polystyrene with
p-divinylbenzene (PS-DVB) must be listed as an already tested core system.
It is one of the important validations of the generalized fragment/reaction
workflow, especially because it exercises aromatic rings, special-bond based
branch/linker connection, improper/planarity handling, and the post-crosslink
geometry cleanup loop for piercing rings.

During the PAM-MBAA goal run, the actual MBAA input `[*:1]NCN[*:2]` exposed a
base Foyer OPLS-AA typing gap for the central `N-CH2-N` methylene. A run-local
and audited SMARTS overlay was added for `opls_244`; this is not hidden as a
production-ready native assignment. The force-field suitability audit records a
pre-overlay atom gap and reports the final status as `extended_provisional`.

The same PAM-MBAA run also exposed missing GROMACS bonded parameters around the
`N-CT-N` bridge. Run-local bonded parameter overlays were added for `N-CT-N`,
`C-N-CT-N`, and `N-CT-N-C`, with explicit provenance as provisional analogs.
These overlays are appended only to the generated force-field copy inside the
PAM-MBAA run package and are included in `bonded_parameter_overlay_audit.*`.

Amide carbonyl improper generation was refined so carbonyl planarity terms are
classified as `amide_carbonyl_planarity` when the carbonyl carbon is bonded to
nitrogen, instead of labeling all carbonyl impropers as ester planarity. The
PAM-MBAA topology then passed minimal and target `grompp`; the target has
120/120 expected special bonds and no missing parameters. The cleanup loop
accepted the 10-chain, DP=150, 60-crosslinker PAM-MBAA target with
`bond_fail_count=0`, `piercing_count=0`, `angle_fail_count=0`,
`planarity_failure_count=0`, and `Fmax=94.394295`.

#### 2026-07-29 DGEBA-DETA Epoxy-Amine Test

The DGEBA-DETA system is different from the previous PE/PS/PHEMA/PAM cases
because it is a staged reaction-template problem rather than a simple
polymer-repeat or preformed crosslinker replacement problem. The first local
reaction state is:

```text
epoxide + primary amine -> beta-hydroxy secondary amine
```

The current run therefore starts with a Stage 0 chemistry/force-field audit and
a Stage 1 local-product smoke test. Web/literature evidence was recorded for
DGEBA/BADGE, DETA, and epoxy-amine ring opening. The implemented local product
package is generated by:

```bash
python -m xpoly_mainline.cli dgeba-deta-input \
  --out-dir xpoly_mainline_20260718/runs/dgeba_deta_20260729_0/stage0_package \
  --run-foyer \
  --foyer-python .conda_xpoly/bin/python
```

Two models are written deliberately. `full_product_model` keeps one unreacted
DGEBA epoxide end and records the Foyer OPLS-AA epoxide typing gap visibly in
`forcefield_coverage_audit.json`. `capped_local_product_model` uses the smaller
post-reaction capped model `COCC(O)CNCCNCCN`, preserving the opened
glycidyl-ether beta-hydroxy secondary-amine environment without the retained
unreacted epoxide. This capped model passed Foyer atom typing and exact
Foyer-to-GROMACS atom-type row mapping.

A DGEBA-DETA-specific RESP runner was added for the capped local product. It
generates ORCA `B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)` input, records
automatically suggested equivalent-atom groups, constrains the Stage 1 capped
model net charge to zero, and will project ORCA native RESP charges onto those
explicit constraints before three-decimal GROMACS charge output.

An attempted `%pal nprocs 8` ORCA run failed because the current shell has no
`mpirun` in `PATH`; ORCA 6.1.1 tried to call `mpirun -np 8`. The calculation was
therefore restarted with `%pal nprocs 1` to validate the chemistry and RESP
workflow first. This is an execution-environment limitation, not a chemical or
force-field failure.

The ORCA run was then successfully executed with 8 MPI processes after loading
`OpenMPI/4.1.6-GCC-13.2.0` outside the sandbox. The capped local product RESP
smoke test passed: ORCA terminated normally, the geometry optimization
converged, the frequency calculation completed with no negative frequencies, a
RESP table was parsed, equivalent-atom and net-charge constraints were applied,
and rounded three-decimal charges summed to the target net charge of zero.

The capped local product was also converted into a run-local GROMACS residue
`DGC`. A fresh force-field copy was written under
`runs/dgeba_deta_20260729_0/stage0_package/local_gromacs/10Q5_DGEBA_DETA.ff`.
The `.rtp` uses Foyer atom types and the three-decimal constrained RESP
charges. GROMACS 2024.4 successfully completed `pdb2gmx`, boxed the local
model, passed `grompp`, and ran a steepest-descent local EM. The local EM
converged to `Fmax < 500` in 10 steps with final maximum force about
`264 kJ mol^-1 nm^-1`.

Stage 2 is not yet force-field-complete. The full one-DGEBA/one-DETA product
with one reacted epoxide-primary-amine bond still retains the other unreacted
DGEBA epoxide end, and Foyer OPLS-AA failed to type that retained epoxide
region. This is recorded as
`stage2_minimal_connected_topology_blocker_audit.json`. The next decision is
whether to add an explicit run-local epoxide SMARTS/parameter overlay with
provenance, switch force field, or restrict the first DGEBA-DETA network test to
fully reacted product states without unreacted epoxide ends.

#### 2026-07-29 Rewritten DGEBA-DETA Goal File

The `goal_20260729_0.md` file was rewritten to provide a clean `/goal` guide for
the DGEBA-DETA epoxy-amine reaction-template workflow. The rewritten goal keeps
the task staged: Stage 0 chemistry and force-field audit, Stage 1 local
epoxy-amine product smoke test, Stage 2 minimal connected DGEBA-DETA topology,
and Stage 3 small network prototype only after Stages 1-2 pass. It explicitly
requires web/literature search, real ORCA-derived RESP charges for production
artifacts, Foyer-to-GROMACS atom-type mapping, bonded-parameter completeness,
cleanup/final QC, visible overlay/blocker audits, and non-overwrite protection
for all previously validated workflows.

#### 2026-07-29 DGEBA-DETA Stage 2 Progress

The DGEBA-DETA workflow was extended with a Stage 2 double-capped connected
product:

```text
COCC(O)CNCCNCCNCC(O)COC
```

This model represents two opened glycidyl-ether end caps connected to one DETA
through two epoxy-amine post-reaction C-N links. It deliberately contains no
unreacted epoxide, because the full one-DGEBA/one-DETA product that retains an
unreacted epoxide still exposes a native Foyer/OPLS-AA coverage gap. The
unreacted-epoxide gap remains recorded in the Stage 0 force-field audit instead
of being hidden by an unvalidated atom-type assignment.

New CLI commands were added:

```bash
xpoly_mainline.cli dgeba-deta-stage2
xpoly_mainline.cli dgeba-deta-stage2-resp
xpoly_mainline.cli dgeba-deta-stage2-topology
xpoly_mainline.cli dgeba-deta-stage3-blocker
```

The Stage 2 product passed Foyer atom typing and exact Foyer-to-GROMACS
atom-type row mapping without an epoxide overlay. ORCA 6.1.1 then completed
`B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)` with 8 MPI processes. The RESP
audit reports normal ORCA termination, converged optimization, completed
frequency analysis, no significant imaginary frequencies, explicit equivalent
atom constraints, and total charge constrained to zero. The Stage 2 GROMACS
topology was built from a run-local `.rtp` using the three-decimal constrained
RESP charges; `pdb2gmx`, `grompp`, and steepest-descent EM passed. The final EM
accepted with `Fmax = 456.75549 kJ mol^-1 nm^-1`, below the 500 threshold.

The Stage 3 small DGEBA-DETA network prototype is now recorded as an
architecture blocker rather than a chemical smoke-test failure. The current
mainline can do polymer-repeat/crosslinker replacement networks and local
explicit-topology tests, but it does not yet have a molecule-level DGEBA/DETA
reaction-template network builder that tracks epoxide sites, primary-to-secondary
amine states, secondary-to-tertiary amine states, conversion, and graph
connectivity. The residual unreacted-epoxide force-field gap must also be solved
before partially cured DGEBA-DETA networks can be called production-ready.

#### 2026-07-29 Full Product Epoxide Overlay Feasibility

A run-local provisional epoxide overlay was added for the full DGEBA-DETA
product that retains one unreacted oxirane end. The native Foyer OPLS-AA XML
still fails on this retained epoxide, but the overlay defines three explicit
types:

```text
opls_xpoly_epox_O
opls_xpoly_epox_CH
opls_xpoly_epox_CH2
```

The SMARTS rules use `C1OC1`-style oxirane ring closure patterns, and the
GROMACS rows copy ether analogs from `opls_180`, `opls_183`, and `opls_182`.
The run-local force-field copy also receives matching `atomtypes.atp` entries.
This is intentionally labeled `provisional_analog`, not production OPLS-AA
parameterization.

The full product overlay feasibility test passed:

```text
Foyer typing: passed
Foyer-to-GROMACS mapping: passed
pdb2gmx/grompp: passed
local EM: Fmax = 341.94965 kJ mol^-1 nm^-1
missing_params = 0
```

The topology feasibility test used stock/analog charges adjusted to neutral
total charge, so it is not a replacement for real ORCA-derived RESP production
charges. The practical result is that the retained-epoxide state is no longer a
hard implementation dead end, but it still needs validated epoxide parameters
and RESP treatment before partially cured DGEBA-DETA networks can be called
production-ready.
## 2026-07-29 - Rewritten DGEBA-DETA Goal File

Rewrote `goal_20260729_0.md` as a clean, self-contained `/goal` guide for the
DGEBA-DETA epoxy-amine workflow test. The rewritten goal keeps the mandatory
web/literature search, non-overwrite requirements, Stage 0-3 structure, real
RESP/ORCA requirements, Foyer-to-GROMACS mapping, explicit audited overlay
handling, topology/cleanup/QC standards, and the recommended `/goal` prompt.

## 2026-07-29 - DGEBA-DETA Retained-Epoxide RESP and Overlay Topology

The retained-epoxide full-product model now has a completed ORCA Opt/Freq/RESP
run. The `full_product_epoxide_overlay/resp_fit_audit.json` reports normal ORCA
termination, converged geometry optimization, completed frequency calculation,
no significant imaginary frequencies, explicit equivalent-atom and net-charge
constraints, and successful rounded RESP charge output.

The full-product retained-epoxide overlay topology was rerun after RESP parsing.
`full_product_epoxide_overlay/full_product_epoxide_overlay_topology_audit.json`
now records `uses_real_resp_charges=true`, `missing_params=0`, total charge 0,
successful `pdb2gmx`/`grompp`, and GROMACS EM convergence with Fmax below
500 kJ mol^-1 nm^-1. The epoxide overlay remains explicitly marked as
analog/provisional rather than production-validated OPLS-AA support.

## 2026-08-10 - DGEBA-DETA Network-Builder Reference From ap4c04208

Checked `relevent_articles/ap4c04208.pdf`, the ACS article "Atomistic Modeling
of Cross-Linking in Epoxy-Amine Resins: An Open-Source Protocol". This paper is
highly relevant for the future molecule-level DGEBA/DETA network builder. It
defines the DGEBA:DETA precursor ratio as 5:2, starts from packed DGEBA/DETA
molecules, searches reactive site pairs by distance, increases the reaction
cutoff from small to large values, reacts one pair at a time, verifies remaining
pairs after each event, performs short intermediate relaxations, updates
topology and molecule IDs, and continues until the target crosslinking degree
or maximum cutoff/iterations is reached.

The explicit reaction event in the paper is: DETA amine nitrogen reacts with a
DGEBA epoxide terminal carbon; the DGEBA epoxide C-O bond and DETA N-H bond are
broken; a new C-N bond and O-H bond are formed. They define crosslinking degree
as reacted amine hydrogens divided by initial potentially reactive amine
hydrogens. This is useful as a template for our future DGEBA/DETA state machine:
epoxide, primary amine, secondary amine, tertiary amine, reacted H count,
topology update, molecule connectivity, and conversion audit.

Important mismatch: their implementation uses LAMMPS `fix bond/break` and
`fix bond/create`, VMD topology updates, real units, full atom style, Class II
COMPASS/PCFF-style parameters, and cross terms. It is therefore not directly
drop-in for the current xpoly GROMACS/OPLS-AA/Foyer/RESP path. The most useful
parts to borrow are the reaction-state algorithm, cutoff schedule, one-event
topology update loop, charge/type update idea, and network audit design. The
force-field files in their Zenodo archive may be useful as implementation
examples, but not as production OPLS-AA parameters.

## 2026-08-12 - Foyer Atom Typing Versus GROMACS OPLS-AA Parameters

Clarified the force-field source rule after the PMMA-TEGDMA 20 mol.% benchmark:
Foyer should be used only to assign OPLS-AA atom types from chemical
environment. The numerical bonded and nonbonded parameters used for GROMACS
topologies should come from the GROMACS OPLS-AA force-field files by the
mapping:

`Foyer atom type -> exact GROMACS atom-type row -> GROMACS bonded class ->
GROMACS bonded parameter`.

The benchmark audit caveat about `improper_O_C_X_Y` should therefore not be
interpreted as using Foyer XML as a parameter source. The improper macro and
its values come from the generated GROMACS-style `ffbonded.itp`, following the
OPLS-AA/GROMACS convention for keeping O-C-X-Y carbonyl groups planar. The
reason it was flagged as provisional is that the workflow generated explicit
RTP/topology improper entries for ester carbonyl planarity and recorded them as
an overlay. The audit wording "Foyer XML has no explicit Improper entries" is
too easy to misread; a clearer future wording is: "Foyer provides atom typing
only; GROMACS OPLS-AA improper macro `improper_O_C_X_Y` was applied explicitly
because generated residues need explicit carbonyl planarity impropers."

The PMMA-TEGDMA 20 mol.% completion report exposed an audit-classification
problem rather than a new force-field failure. Earlier successful cases such as
PS/p-DVB aromatic rings and PMMA/PHEMA/EGDMA carbonyls used the same principle:
GROMACS supplies native improper macro values and xpoly generates the atom
quartets from the complete molecular graph. The new completion audit reports
any active "overlay" as a caveat, so standard generated improper assignments
were grouped with genuinely provisional parameter overlays. Future
classification should split these cases:

- `native_parameter/generated_assignment`: standard GROMACS OPLS-AA macro exists
  and xpoly only generated audited atom quartets; this should be accepted when
  expected counts, tuple uniqueness, macro presence, `grompp`, and planarity QC
  pass.
- `provisional_parameter_overlay`: xpoly adds or analogizes missing numerical
  bonded parameters; this should remain a production caveat.

Under this distinction, PMMA-TEGDMA's `improper_O_C_X_Y` carbonyl terms are best
described as native GROMACS parameters with generated assignments, not as a
force-field-parameter caveat.

## 2026-08-12 - Remaining GMXPolymer Systems After PMMA-TEGDMA

After the PMMA-TEGDMA 20 mol.% benchmark, the two main GMXPolymer examples not
yet covered by the current xpoly mainline are thiophene polymerization and the
TMC/TTSBI multisite aromatic ester network.

Thiophene polymerization is challenging because it is not a pre-existing
linear-chain CRU plus a separate crosslinker. It is a monomer-polymerization
problem: thiophene units couple through reactive ring carbons, forming a
2,5-coupled polythiophene-like chain/network. To support it cleanly, xpoly
would need a monomer-network or reaction-template mode that can grow chains by
forming bonds between monomer units, remove/replace the leaving hydrogens at
reacted aromatic carbons, update aromatic product states and impropers, and
handle sulfur-containing OPLS-AA atom typing and parameter audits. It is a good
test of aromatic heterocycle handling and polymerization topology updates, but
it does not fit the current residue-replacement crosslinker abstraction.

The TMC/TTSBI system is challenging for a different reason. It is a
multifunctional step-growth aromatic ester network built from monomers such as
TMC and TTSBI, with multiple reactive sites per molecule. There is no simple
"ten prebuilt chains with DP N" scaffold. The workflow would need to pack
monomers, select distance-based phenolic-O/carbonyl-C reaction pairs, delete or
account for leaving groups according to the chosen chemical representation,
generate ester product states, update molecular connectivity after each
reaction, and audit dense aromatic/carbonyl improper coverage. This is closer
to PXLink/MembrFactory-style monomer-network construction than to the current
CRU branch replacement workflow.

Therefore the main obstacle for both remaining GMXPolymer systems is not just
Foyer typing or a missing parameter lookup. It is the construction model:
current xpoly is strongest for clear CRU-chain + branch residue + difunctional
crosslinker systems, while thiophene and TMC/TTSBI require a reaction-template
network builder with product-state topology updates.

## 2026-08-12 - HTPolyNet Literature/Tool Discussion

HTPolyNet is an open Python/GROMACS workflow for high-throughput atomistic
polymer network construction. Its public README describes it as taking monomer
structures, polymerization chemistry, and system-size/composition options, then
generating atomistic crosslinked polymer networks with GROMACS topology files.
It uses GAFF through AmberTools (`antechamber`, `parmchk2`, and `tleap`) rather
than the current xpoly OPLS-AA/Foyer/GROMACS-OPLS/RESP route.

The tutorial systems currently visible in the official documentation include
linear styrene/polystyrene examples, DGEBA-PACM epoxy thermoset, BisGMA-styrene
thermoset, and a furan-based epoxy thermoset. The DGEBA-PACM tutorial shows an
iterative CURE-style flow: setup many molecule templates, densification,
precure, repeated cure iterations with distance search, optional drag/pull steps
for late reactive pairs, capping of unreacted sites, postcure, and final GROMACS
outputs. This is useful for xpoly because it demonstrates robust bookkeeping of
conversion, template/product states, relaxation stages, and final property-ready
structures.

For near-term xpoly benchmarking, the best HTPolyNet-aligned target is not an
epoxy network, because epoxy curing is still outside the mature CRU-branch
replacement mode. A better short-term use is a styrenic/vinyl system:
poly(4-methyl styrene) as a non-crosslinked chemical-input/typing/RESP/RTP
regression, and later BisGMA-styrene or vinyl-ester/styrene as a crosslinked
target after the reaction-template/product-state builder is extended.

Main comparison points to absorb:

- HTPolyNet uses GAFF/AmberTools; xpoly uses Foyer for atom identity, GROMACS
  OPLS-AA for parameters, and ORCA/RESP for charges.
- HTPolyNet is reaction-template/dynamic cure oriented; current xpoly is
  strongest when the post-reaction residue/linker product state is predefined.
- HTPolyNet's cure loop has useful concepts for xpoly's future network builder:
  conversion audit, late-stage pair dragging, batching minimum bonds per
  iteration, capping unreacted sites, and standard post-build property workflows.

## 2026-08-12 - Vinyl-Ester/Styrene Structure

Clarified the chemistry behind the HTPolyNet-style vinyl-ester/styrene target.
In this context "vinyl ester resin" usually means a bisphenol-A epoxy-derived
dimethacrylate or diacrylate oligomer, commonly made by reacting a DGEBA-type
epoxy backbone with methacrylic or acrylic acid. Styrene is a reactive diluent
and comonomer. During curing, the terminal methacrylate/acrylate C=C groups and
styrene vinyl groups copolymerize by a free-radical mechanism.

Therefore the product is not a simple pre-existing linear CRU chain plus a
small difunctional crosslinker. It is a radical-cured thermoset network whose
backbone includes bulky bisphenol-A/ether/hydroxypropyl/ester segments, while
styrene units are incorporated into the growing vinyl backbone between or near
vinyl-ester oligomer arms. This makes it a medium-term target for xpoly: useful
because it is styrenic/methacrylate-like, but it likely needs a reaction-template
network builder or a carefully predefined product-state network fragment rather
than the current sparse CRU branch-replacement abstraction.

## 2026-08-12 - Formal Benchmark Table Started

Created `Formal_benchmark_table.md` in the mainline folder to record current
product-state-mode benchmarks with machine-readable audit evidence. The table
separates complete current-mainline passes from legacy/regression evidence and
records scale, chemistry abstraction, literature relevance, final QC, RESP
status, and force-field caveats. It also records the clarified improper
classification rule: native GROMACS improper macros with xpoly-generated
quartets should be treated as `native_gromacs_parameter /
generated_improper_assignment`, not as provisional numerical parameter overlays.

## 2026-08-12 - REACTER / LAMMPS fix bond/react Literature Discussion

Discussed REACTER and LAMMPS `fix bond/react` as the next literature comparator
after GMXPolymer, HTPolyNet, and PXLink. REACTER is highly relevant because it
uses explicit pre- and post-reaction templates, graph matching, atom mapping,
and topology updates. This is close in spirit to xpoly's product-state
philosophy: the local product chemistry is known before the network is built.

The main difference is the construction mechanism. REACTER performs dynamic
reaction events during LAMMPS simulations: candidate reactive sites are found,
the local environment is matched against a reactant template, and the local
topology is converted to a product template. xpoly's current mode instead
constructs the final product-state residue/linker topology first and then uses
GROMACS residue/topology generation plus cleanup.

The useful lessons for future xpoly development are: store explicit pre/post
reaction templates, keep atom mapping auditable, validate the local environment
before accepting a reaction, record deleted/created bonds and atom state
changes, and use product templates as the authority for post-reaction atom
types, charges, and bonded terms. REACTER is therefore a key design reference
for the future reaction-template network-builder mode. For the current mode,
nylon-6,6 and polystyrene examples are better treated as non-crosslinked or
family-level validation targets rather than immediate crosslinker benchmarks.

Correction/clarification: nylon-6,6 was not merely a future idea. It was already
tested during the 20260715 chemical-input/residue-state goal. That test produced
`chem_input_rules_20260715/generated_rtp/nylon66_draft.rtp`, a draft RTP audit,
capped model plans, and an alternating-residue plan. The full composite repeat
`-NH-(CH2)6-NH-C(=O)-(CH2)4-C(=O)-` was found too flexible/slow for practical
ORCA optimization in that goal, so the recorded recommendation was to use
smaller alternating diamine-derived and diacid-derived residue states:
`NY66A_HEAD`, `NY66A_MIDDLE`, `NY66B_MIDDLE`, and `NY66B_TAIL`. Therefore
nylon-6,6 should be described as prototyped at the chemical-input/RTP level but
not yet migrated into the current full mainline validation path with reviewed
Foyer-to-GROMACS typing, production RESP, amide improper/torsion audit,
`pdb2gmx/grompp`, and final QC.

Also clarified that cross-residue improper dihedrals are not merely a future
need. They have already been implemented and tested in current mainline
crosslinked systems. When a planar carbonyl center has one substituent across a
`specbond`-connected residue boundary, xpoly writes a
`cross_special_bond_improper_templates.csv/json` record during force-field/RTP
generation. After `pdb2gmx` assigns final atom IDs, the topology stage appends
the corresponding improper to `[ dihedrals ]` and records
`topology_augmentation_audit.json`.

Validated examples include:

- PHEMA-EGDMA: one cross-residue ester-carbonyl template, expanded to 120 active
  impropers; `required_cross_special_bond_improper_count=120`,
  `added_count=120`, accepted.
- PAM-MBAA: one cross-residue amide-carbonyl template, expanded to 120 active
  impropers; `required_cross_special_bond_improper_count=120`,
  `added_count=120`, accepted.
- PMMA-TEGDMA 20 mol.%: one cross-residue ester-carbonyl template, expanded to
  500 active impropers; `required_cross_special_bond_improper_count=500`,
  `added_count=500`, accepted.

Therefore future nylon-6,6 work should reuse this existing cross-residue
improper machinery for inter-residue amide planarity instead of treating it as a
new unimplemented concept.

## 2026-08-12 - Polymatic Systems Discussion

Clarified what systems Polymatic has dealt with. The original 2013 Polymatic
paper describes the method as tested on six linear glassy polymers spanning
different functionality, polarity, and rigidity. The accessible abstracts and
tool summaries emphasize the class of systems rather than listing every polymer
name. The 2014 AIChE Polymatic presentation broadens the demonstrated examples
to glassy linear polymers, hypercrosslinked polymers, thermally post-crosslinked
copolymers, copolymers, complex ladder backbones, and network polymers. In
Polymatic-style later literature, the method or its extensions have also been
used for ion-exchange membranes, epoxy crosslinking examples, PIM-1/SBAD/DUCKY
microporous polymer models, and other porous or membrane polymer systems.

For xpoly, the important point is that Polymatic is not a single-chemistry
benchmark. It is a general simulated-polymerization construction algorithm. The
near-current-mode takeaways are linear glassy polymers and PIM/ladder/backbone
tests; the future reaction-template-mode takeaways are hypercrosslinked,
post-crosslinked copolymer, network polymer, ion-exchange membrane, and epoxy
construction examples.

Clarified the crosslinked systems specifically associated with Polymatic or
Polymatic-style usage. The original 2013 Polymatic paper is mainly a
linear-glassy-polymer demonstration, but later Polymatic applications include:
thermally crosslinked octene-styrene-divinylbenzene (OS-DVB) copolymers;
hypercrosslinked polystyrene-family systems such as
poly(styrene-co-vinylbenzyl chloride-co-divinylbenzene); earlier
poly(dichloroxylene) microporous/crosslinked polymer networks; conjugated
microporous polymer networks; and later epoxy crosslinking examples where
Polymatic was used to create DGEBA-amine crosslinks such as DGEBA-PACM or
DGEBA-D400. For the current xpoly product-state mode, the most chemically
aligned Polymatic crosslinked target is the styrene/DVB family. The epoxy
examples belong to the future reaction-template network-builder mode.

Discussed poly(dichloroxylene), especially p-DCX, as a Polymatic/microporous
network target. The relevant chemistry is self-condensation of
bis(chloromethyl)benzene-type monomers under Friedel-Crafts conditions. A
chloromethyl group and an aromatic C-H site react to form an aryl-methylene-aryl
bridge, with HCl as the conceptual byproduct:
`Ar-CH2-Cl + Ar-H -> Ar-CH2-Ar + HCl`. The resulting material is a
hypercrosslinked aromatic microporous network rather than a pre-existing chain
with a separate crosslinker.

For current xpoly, poly(dichloroxylene) is not a clean CRU branch-replacement
target. The workflow would need to choose many aromatic reactive sites, delete
chlorine and aromatic hydrogen atoms, update local aromatic substitution states,
generate aromatic impropers for multiply substituted rings, derive charges for
several reaction states, and preserve microporosity through an iterative
polymerization/relaxation process. It is therefore a strong future benchmark for
the reaction-template network-builder mode. A useful intermediate smoke test
would be a local p-DCX dimer/trimer product template with audited atom mapping,
H/Cl deletion, `Ar-CH2-Ar` bond formation, RESP, Foyer-to-GROMACS mapping, and
aromatic improper generation.

Additional Polymatic or explicitly Polymatic-style crosslinked/network systems
identified for future xpoly benchmarking include:

- OS-DVB thermally crosslinked octene-styrene-divinylbenzene copolymers
  (`10.1021/jp409664d`). This is close to current xpoly's styrenic product-state
  mode because a prebuilt vinyl copolymer can be post-crosslinked through DVB.
- Hypercrosslinked poly(styrene-co-vinylbenzyl chloride) HCPs
  (`10.1021/ma500579x`). These use Friedel-Crafts-style methylene bridge
  formation from VBC chloromethyl groups and aromatic sites; VBC content controls
  crosslinking degree and pore collapse.
- Hypercrosslinked poly(styrene-co-vinylbenzyl chloride-co-divinylbenzene)
  (`10.1016/j.polymer.2016.07.002`). DVB content ranges from 0 to 50 mol% and
  tunes BET surface area, pore volume, and H2/CO2 adsorption.
- Poly(dichloroxylene) microporous network (`10.1021/ma200303p`), and the older
  related polyDCX network simulation (`10.1021/jp806397f`). These are
  self-condensing bis(chloromethyl)aromatic networks.
- Pyrene-based conjugated microporous polymers (`10.1021/je5002329`). These are
  network/CMP systems where monomer composition controls crosslinking degree,
  porosity, strained ring formation, and optical properties.
- Hypercrosslinked polymers containing Tg-enhancing comonomers
  (`10.1016/j.polymer.2014.12.065`). These incorporate substituted
  stilbene/styrene and N-aryl maleimide alternating sequences before
  hypercrosslinking, coupling chain rigidity, Tg, and porosity.
- DGEBA-PACM and DGEBA-D400 epoxy networks in later Polymatic-based preparation
  workflows, e.g. all-atom/CG epoxy resin work using Polymatic to create
  DGEBA-amine crosslinks (`10.1038/s41524-021-00634-1`). These are useful for
  the future reaction-template mode rather than current CRU branch replacement.

Near-term current-mode priority from this Polymatic family should remain the
styrene/DVB/VBC systems. The HCP/CMP/DCX/epoxy systems are valuable, but they
need reaction-template construction with H/Cl deletion, aromatic substitution
state updates, dense ring/improper auditing, and porosity-preserving virtual
synthesis.

## 2026-08-12 - HCP St/VBC As Next Product-State Extension Target

Decided to focus next on hypercrosslinked
poly(styrene-co-vinylbenzyl chloride), DOI `10.1021/ma500579x`, as the first
Polymatic HCP target for xpoly's current product-state mode with a small
chemistry extension.  Local files checked:
`relevent_articles/ma500579x.pdf` and
`relevent_articles/ma500579x_si_001 (1).pdf`.

The SI Figure S1 defines styrene and VBC repeat units for Polymatic.  Linear
polymerization uses Lc1/Lc2 atoms.  Hypercrosslinking uses VBC `Cc2` and
aromatic `Ccp` sites.  In Polymatic's united-atom simplification, chlorine atoms
are ignored, so the algorithm only forms a bond between the reactive atoms and
does not explicitly delete atoms.

For all-atom xpoly, this simplification should be made chemically explicit:

```text
VBC benzyl site:     Ar-CH2-Cl
aromatic acceptor:   Ar-H
product bridge:      Ar-CH2-Ar
leaving atoms:       Cl from VBC and H from aromatic acceptor
```

The required small extension is therefore not a new independent crosslinker
mode, but an atom-deletion/product-state aromatic substitution mode:

1. represent St and VBC as CUs in a styrenic copolymer;
2. select VBC benzyl sites and aromatic acceptor sites for hypercrosslinking;
3. delete VBC chlorine and acceptor aromatic hydrogen in the product state;
4. change the acceptor aromatic atom from aromatic C-H to substituted aromatic
   C-R;
5. create the `Ar-CH2-Ar` bridge;
6. regenerate aromatic impropers and force-field/RTP records;
7. run the existing topology plus cleanup/QC pipeline.

This makes HCP St/VBC suitable after a focused extension.  It is less
plug-and-play than OS-DVB, but still much closer to current xpoly than CMP,
polyDCX, or epoxy networks.

## 2026-08-13 - 2D Membrane Geometry Mode From Provided Scripts

The folder `Algorithms_for_building_2D_membrane/` was reviewed as the main
reference for a future `--geometry membrane_2d` option.  The provided scripts
confirm that the original membrane workflow is intentionally a 2D crosslinked
slab workflow, not a generic 3D bulk network workflow.

The central membrane rule is:

```text
Crosslinks may use periodic images in x and y, but not in z.
```

This is implemented through `XLINK_PBC_DIMENSIONS=xy`,
`XLINK_DOUBLE_Z_BEFORE_XLINK=0`, `DIRECT_XLINK_FROM_FIRST_ANNEALING=1`, and
`REINSERT_CL_BEFORE_LAMMPS=0`.  In `xlink_full_pipeline_v5.py`,
`--pbc_dimensions xy` is passed into the MIC distance calculation, midpoint
calculation, and endpoint reimaging for `pdb2gmx/specbond`, so this is a real
geometric rule rather than only documentation.

The useful abstractions to port into xpoly mainline are:

1. separate chemistry input from geometry mode;
2. expose `--geometry bulk_3d|membrane_2d`;
3. for `membrane_2d`, preserve x/y periodic crosslinking while forbidding
   z-boundary crosslinks;
4. infer a membrane-relative z frame from occupied polymer sites;
5. select crosslinks using per-chain endpoint quotas, xy-bin balance,
   membrane-relative z-bin balance, endpoint-z-bin balance, chain-pair caps,
   partner coverage, and sequence-bin spacing;
6. keep crosslinker coordinates from the insertion algorithm rather than
   deleting/reinserting crosslinkers randomly before LAMMPS;
7. require `pdb2gmx/specbond` `missing=0` before relaxation;
8. run InterMol-backed LAMMPS soft relaxation with z walls and xy-coupled high-T
   NPT, then GROMACS minimization/annealing;
9. evaluate candidates with membrane-specific QC metrics;
10. generate multiple dry candidates and choose the final membrane using hard
    gates plus Pareto/compromise ranking.

The scripts also show what should not be copied blindly.  The current
`xlink_full_pipeline_v5.py` is chemistry-specific: it identifies eligible `2R`
residues through atom `N2`, replaces selected residues with a `2C*` fragment,
renames neighboring residues to `2CU/2CD`, and writes fixed specbond rules for
`C01-C04`.  In xpoly this should become a generic residue/port based
crosslink-insertion interface, while preserving the membrane selector and QC
logic.

`dry_membrane_qc_v5.py` records per-candidate membrane metrics such as
polymer/crosslinker xy uniformity, membrane thickness CV, in-plane anisotropy,
top-bottom imbalance, crosslinker z distribution, chain endpoint CV, chain-pair
coverage, and partner degree.  `finalize_dry_candidates_v5.py` then enforces
hard gates.  For thick 2D membranes, global `chain_pair_cv` is reference-only by
default; the more appropriate hard gates are local/opportunity metrics such as
`opportunity_pair_cv`, `local_z_pair_cv`, `local_z_pair_max`,
`endpoint_z_gap_le1_fraction`, `endpoint_z_gap_max`, and endpoint-z-bin
uniformity.

## 2026-08-13 - Recheck of SMILES-Style CLI for the Original 20260702 Pyridine/Block System

The old 20260702 2D membrane workflow was rechecked after the question of
whether the original 4-ethylpyridine/block-polymer system had already been
generated through the SMILES-style CLI.

The runnable old workflow is still the residue/template workflow, not a
SMILES-style chemistry-input workflow.  `Algorithms_for_building_2D_membrane`
and the 20260702 scripts use fixed residue names and environment variables:
`1S5`, `1R5`, `2R`, `2CU`, `2CD`, `3R`, `3E`, and crosslinker residue `2C5`.
The actual crosslinking logic selects eligible `2R` residues, inserts a
prebuilt `2C5` fragment, renames neighboring residues to `2CU/2CD`, and relies
on fixed `specbond.dat` rules.

The later generalized regression
`regression_20260702_generalized_20260713/` also did not regenerate the old
chemistry from SMILES.  It started from
`20260702/dry_membrane_candidate_source/common_uncrosslinked.gro`,
`start.top`, `10Q5.ff`, and a validated `2C.pdb`/`2C5` template, then applied
the generalized cleanup loop.  Its audit records crosslinked fragment
`2C5`, net charge `+2`, and special-bond checks, but no SMILES-style chemical
input.

What did happen is a design/prototype discussion on 2026-07-14 to see whether
the original single-chain sequence could be described by the newer
chemical-input ideas.  The recognized chain pattern was:

```text
1S5 + 14 * (2R x8 + 3R + 1R5) + 2R x8 + 3E
```

This established that the original system is a regular block/state polymer and
would need a block-sequence input grammar or YAML/JSON residue-state
description, not just a single `--CRU` string.

The successful SMILES-style CLI audits found in `xpoly_mainline_20260718/runs`
cover PE, PE-aromatic/para-phenylene, three-CU copolymer, PMMA/PHEMA/PAM
crosslinker tests, and PMMA/TEGDMA.  No `chemical_input_audit.json` was found
for the old 20260702 pyridine/block system.

Clarification: the original 20260702 polymer **was** handled in `/goal` mode,
but as a regression/generalization target rather than as a SMILES-style CLI
chemical-input target.  `goal_20260713_1.md` explicitly includes "System B:
20260702 original crosslinked membrane regression".  The completed regression
started from the original `common_uncrosslinked.gro`, `start.top`, `10Q5.ff`,
`specbond.dat`, and `residuetypes.dat`, inserted 120 `2C5` crosslink fragments,
checked 480 expected `2CU/2CD - 2C5` special-bond endpoints with `missing=0`,
and finished the latest cleanup loop with `Fmax=493.81232`,
`missing_params=0`, `bond_fail_count=0`, and `piercing_count=0`.

Therefore the accurate statement is:

```text
The original polymer was processed by a /goal-run generalized regression, but
that run reused the existing 20260702 residue/template/force-field definition.
It was not generated from the newer SMILES-style CLI chemistry input.
```

### Complete `goal*.md` Check

All `goal*.md` files were searched for the original-system terms `20260702`,
`dry_membrane_candidate_source`, `2C5`, `1S5`, `1R5`, `2CU`, `2CD`, and for
SMILES-style terms such as `SMILES`, `SMARTS`, `--CRU`, and `chemical input`.

The original 20260702 polymer appears as an actual `/goal` target in several
files:

- `goal_20260703_1.md`: starts from
  `original_flow_recalc_20260703_x4_exact2/opt.gro` and develops
  GROMACS-based ring-piercing cleanup.
- `goal_20260703_2.md`: explicitly tests a revised cleanup workflow for the
  20260702 crosslinked membrane system, starting from
  `20260702/dry_membrane_candidate_source`, building 120-crosslink structures
  by replacing `2R` residues with known `2C/2C5` local structures.
- `goal_20260704_0.md`: continues the 20260703 120-crosslink membrane cleanup
  work and adds strict force-field bond-length QC/repair around `2C5`, `2CU`,
  `2CD`, and related residues.
- `goal_20260705_0.md`: strengthens the final unconstrained EM audit for the
  50-sample original-system set and requests another new 50-sample validation
  set generated from `20260702/dry_membrane_candidate_source`.
- `goal_20260713_1.md`: explicitly contains "System B: 20260702 original
  crosslinked membrane regression" and requires the generalized workflow to
  reproduce the original fragment-replacement route.
- `goal_20260713_1_completion_matrix.md`: records the corresponding passed
  evidence for the 20260702 regression: net charge `+2`, 480 special-bond
  endpoints checked with `missing=0`, and final cleanup QC clean.

The SMILES-style CLI goal files do not show a successful SMILES-input build of
the original 20260702 system:

- `goal_20260715_0.md` develops mapped SMILES/SMARTS command-line rules for
  uncrosslinked PE, PP, PVC, PS, and nylon66 residue/RTP generation, with no
  crosslinker chemistry.
- `goal_20260717.md` targets PE `--CRU "[*]CC[*]"` and explicitly says not to
  attempt the original 20260702 system.
- `goal_20260723_0.md` targets PE with an aromatic two-port crosslinker from
  chemical strings.
- `goal_20260724_0.md` and later chemistry-input goals target other systems
  such as the three-CU copolymer, PMMA/PHEMA/PAM/TEGDMA, etc.; their 20260702
  mentions are protected-regression/reference notes, not original
  pyridine/block-system SMILES input.

Conclusion from the complete goal-file check: the original system was
definitely handled by multiple `/goal` tasks, but as a residue/template
20260702 workflow and regression target.  No goal file shows that this original
system was successfully generated from the newer SMILES-style CLI.

## 2026-08-13 - Proposed SMILES-Style CLI for the Original 4VP/Zwitterion Block System

The user proposed a `copolymer-input` command with a 10-CU ordered CRU:

```text
CU0 = [*]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]
CU1-CU8 = [*]C(c1ccncc1)C[*]
CU9 = [*]C(c1ccccc1)C[*]
```

This is a reasonable first chemical-input abstraction for the original
sequence because repeating this 10-CU CRU 15 times gives the same high-level
composition as the old 150-residue chain: 15 zwitterionic pyridinium-sulfonate
units, 120 vinylpyridine units, and 15 styrene/phenyl units.  It also matches
the previous recognition that the old chain can be viewed as a regular
block/state sequence rather than a single homogeneous repeat.

Important caveats before running it:

- The current validated `copolymer-input` design historically used one
  `--branching-index`; a list such as `--branching-index 2 3 4 5 6 7 8` should
  be treated as a new required feature, not assumed to already work.
- If the intent is to allow all eight vinylpyridine CUs in each 10-CU CRU to
  be crosslinkable, the branchable indices should probably be `1 2 3 4 5 6 7
  8` under zero-based indexing.  The proposed `2..8` excludes the first
  vinylpyridine after the zwitterionic CU, which may be intentional but changes
  the crosslinkable-site count from 120 to 105 over 15 CRUs.
- The post-reaction branching residue should use pyridinium nitrogen syntax,
  preferably an explicit mapped form such as
  `[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`, rather than neutral aromatic
  `n([*])`.  Crosslinking through pyridine N quaternizes the N and contributes
  +1 charge per reacted branch.
- The current option name `--crosslinker-charge 2` is semantically ambiguous.
  For this chemistry, the PEG/epoxide-derived linker body is neutral, while
  the two reacted pyridine branches carry +2 total.  The better long-term
  interface should distinguish `linker_charge = 0`, `branch_charge = +1`, and
  `crosslinked_product_charge = +2` (or explicitly state that the existing
  `crosslinker_charge` means the retained `branch_A + linker + branch_B`
  charge constraint).
- For a 10-CU whole-CRU residue, `CRU_BRANCH` is not a single state if multiple
  indices can branch.  At minimum there should be branch states grouped by
  local context, for example branch at `CU1` near zwitterion, branch at
  internal `CU2-CU7`, and branch at `CU8` near styrene.  If using the proposed
  `2..8`, there are at least internal-pyridine and styrene-neighbor branch
  contexts.
- Whole-CRU RESP and atom-typing models for a 10-CU CRU will be much larger
  than the previous 3-CU test.  This may be expensive for ORCA/RESP.  A future
  production design may need a sequence-of-CU residue model rather than one
  enormous whole-CRU residue.
- The ordinary CU charges can remain all zero because both the zwitterionic
  pyridinium-sulfonate CU and the neutral vinylpyridine/styrene CUs are net
  neutral.  The reacted branch state is different and should be given explicit
  positive charge constraints.

Recommended cleaned-up mapped form for discussion:

```text
--CRU \
  '[*:1]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*:2]' \
  '[*:1]C(c1ccncc1)C[*:2]' ... \
  '[*:1]C(c1ccccc1)C[*:2]'
--branching-residue '[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]'
--branching-index 1 2 3 4 5 6 7 8   # if all 4VP CUs are eligible
--linker '[*:1]CC(O)OCCOCCOCCOCCOCCOCCOC(O)C[*:2]'
--linker-charge 0
--branch-charge 1
--crosslinked-product-charge 2
```

The existing command is therefore chemically promising, but it should be
treated as the specification for the next extension rather than as a command
that the current mainline can safely run unchanged.

## 2026-08-14 - RESP Model Granularity for Large Multi-CU CRUs

The user identified that whole-CRU RESP models are too expensive for large
ordered CRUs such as the original 10-CU 4VP/zwitterion/styrene block-like
sequence.  The agreed near-term design is to use the ordered multi-CU CRU only
for chain-sequence generation, but to use CU/state-level residue definitions
for RTP/RESP/atom typing.

For ordinary CU/state RESP charges, the default model should be local and
capped:

```text
resp_cap - CU_state - resp_cap
```

This is preferred over:

```text
neighbor_left - CU_state - neighbor_right
```

at the current stage because neighbor-context RESP models can become too large,
especially for intrinsically long CUs such as nylon-66 components.  Neighbor
context may be revisited later as an optional higher-accuracy mode, but it
should not be the default requirement.

For crosslinked VP/pyridinium branch-state RESP charges, the current default
model should also stay minimal:

```text
resp_cap - VP_BRANCH - resp_cap
             |
           XLINK
             |
resp_cap - VP_BRANCH - resp_cap
```

The charge constraints should be explicit and auditable.  For the proposed
4VP crosslink case, the retained crosslinked product is expected to have
`+2` total charge because each reacted pyridine branch is quaternized.  The
linker body itself can still be regarded as neutral if the implementation
separates branch charge and linker charge.

## 2026-08-14 - Per-CU Directional RESP Cap Input

The user proposed keeping a single conceptual `--resp-cap` option, but allowing
one cap specification per CU.  This is preferred over only having global
`--left-resp-cap` and `--right-resp-cap` options because multi-CU CRUs may have
different chemical boundary environments for each CU.

Rule:

```text
There must be one --resp-cap entry per CU in --CRU order.
Each entry may contain either:
  one cap SMILES/SMARTS  -> use it for both left and right caps of that CU
  two cap SMILES/SMARTS -> first is left_resp_cap, second is right_resp_cap
```

Example target semantics for:

```text
--CRU '[*]NCCN[*]' '[*]C(=O)CCC(=O)[*]' '[*]OCC(=O)[*]'
```

can be expressed as:

```text
CU0: left_resp_cap = [*]C(=O), right_resp_cap = [*]C(=O)
CU1: left_resp_cap = N[*],      right_resp_cap = O[*]
CU2: left_resp_cap = [*]C(=O), right_resp_cap = N[*]
```

A robust CLI spelling should avoid Python-list syntax because shell quoting and
argparse parsing become fragile.  The preferred command-line form is repeated
`--resp-cap` flags:

```bash
--resp-cap '[*]C(=O)' \
--resp-cap 'N[*]' 'O[*]' \
--resp-cap '[*]C(=O)' 'N[*]'
```

This keeps the user-facing concept as one option while still allowing
directional per-CU caps.  The parser should validate that the number of
`--resp-cap` entries equals the number of `--CRU` components, and that every
entry contains either one or two cap strings.  The audit should expand and
write the resolved caps explicitly for every CU:

```text
CU_index, input_cap_tokens, left_resp_cap, right_resp_cap
```

Port semantics remain directional: the left cap attaches to the CU's left/port
1 polymerization site and the right cap attaches to the CU's right/port 2
polymerization site.

## 2026-08-14 - Proposed 181 2D Membrane Goal Input

The user proposed using the SMILES-style `copolymer-input` interface plus the
2D membrane-building algorithms from `Algorithms_for_building_2D_membrane/` to
build a 2D membrane model of system `181`.

Intended chemistry input:

```bash
python -m xpoly_mainline.cli copolymer-input \
  --name 181 \
  --CRU \
    '[*]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccncc1)C[*]' \
    '[*]C(c1ccccc1)C[*]' \
  --branching-residue '[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]' \
  --branching-index 1 2 3 4 5 6 7 8 \
  --crosslinker '[*:1]CC(O)OCCOCCOCCOCCOCCOCCOC(O)C[*:2]' \
  --CU-charge 0 0 0 0 0 0 0 0 0 0 \
  --starting-cap H \
  --resp-cap '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' \
             '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' '[C[*]]' \
  --ending-cap H \
  --crosslinker-charge 2 \
  --out-dir runs/my_system/package
```

The user's draft command omitted the `--CRU` flag before the ten CU strings.
The current mainline CLI expects `--CRU`; accepting positional CU strings would
be a separate CLI extension and should not be assumed unless explicitly
requested.

Target model:

```text
system name: 181
geometry mode: 2D membrane
chains: 10
CUs per chain: 150
CRU definition: 10 ordered CUs
CRUs per chain: 15
branch-eligible CU indices: 1,2,3,4,5,6,7,8
```

The 2D membrane construction should refer to
`Algorithms_for_building_2D_membrane/`, especially the idea that crosslink
selection may use x/y periodicity but should not form artificial z-boundary
crosslinks.  The new implementation does not need to copy the old scripts
exactly, but should preserve their relevant algorithmic ideas: 2D slab
geometry, balanced crosslink selection, membrane-aware z handling, candidate
audits, and strict post-build cleanup/QC.

The RESP model granularity for this target should remain CU/state-level:

```text
resp_cap - CU_state - resp_cap
```

and for the crosslinked branch:

```text
resp_cap - VP_BRANCH - resp_cap
             |
           XLINK
             |
resp_cap - VP_BRANCH - resp_cap
```

The retained crosslinked product charge constraint is `+2`, reflecting two
quaternized pyridinium branch sites connected by a neutral linker body.

A formal `/goal` specification for this task was written as
`goal_20260814_0.md`.  It defines the exact corrected `--CRU` input, the
CU/state-level RESP rule, per-CU `--resp-cap` parsing, the 10-chain x 150-CU
2D membrane target, branch indices `1..8`, default full target of 120
crosslinks, topology/specbond requirements, latest cleanup/QC requirements, and
blocker reporting criteria.

## 2026-08-14: CRU_start-CRU_normal-CRU_end For Atom Typing

The user proposed using a `CRU_start-CRU_normal-CRU_end` oligomer for atom
typing.  This is chemically reasonable as a whole-CRU environment model and can
be useful for assigning Foyer/OPLS atom types because it exposes inter-CU
neighbors at both ends of a normal CRU.  For system 181, however, it should be
used carefully:

- It is suitable as an auxiliary atom-typing context.
- It should not replace the CU/state-level RESP model, because the 10-CU CRU is
  too large for practical RESP calculations and only CU1-CU8 are branch eligible.
- For ordinary atom typing, the middle CRU in
  `CRU_start-CRU_normal-CRU_end` can provide the production atom types for each
  CU in its ordinary chemical environment.
- For branch/crosslinked atom typing, a separate branch-state context is still
  required.  The model should include the affected CRU with the selected CU
  replaced by the branching residue and connected to the crosslinker/product
  environment.  If all branch-eligible CUs are chemically equivalent and have
  equivalent left/right neighbors, one branch-state typing model can be shared;
  otherwise the workflow should generate one per distinct branch-state context.
- The downstream implementation should project atom types from these typing
  context models back onto CU-state residue templates, then combine them with
  CU/state-level RESP charges to write RTP/HDB/specbond files.

Recommended policy: separate the two contexts.

```text
Atom typing context:
  CRU_start - CRU_normal - CRU_end

RESP charge context:
  resp_cap - CU_state - resp_cap

Crosslinked RESP context:
  resp_cap - branch_CU_state - resp_cap
              |
            XLINK
              |
  resp_cap - branch_CU_state - resp_cap
```

This preserves the chemical environment needed for atom typing while keeping
the RESP calculations computationally manageable.

Follow-up refinement from the user: atom typing is much cheaper than RESP, so
crosslinked atom typing should use a larger CRU-neighborhood context while RESP
continues to use the compact CU/state model.  Recommended policy:

```text
Crosslinked RESP:
  resp_cap - branch_CU_state - resp_cap
              |
            XLINK
              |
  resp_cap - branch_CU_state - resp_cap

Crosslinked atom typing:
  CRU_start - branch_CRU_normal - CRU_end
                  |
                XLINK
                  |
  CRU_start - branch_CRU_normal - CRU_end
```

This is safer for atom typing because neighboring CUs in the CRU can influence
the local SMARTS environment around the branch CU and adjacent atoms.  The
workflow should generate one crosslinked typing context for each distinct
branch-state environment, where distinctness is determined by at least:

- branch CU index within the ordered CRU;
- ordinary/terminal CRU context if terminal branching is allowed;
- left/right neighbor CU identities;
- branch residue and crosslinker chemistry;
- retained product charge state.

For system 181, CU1-CU8 are chemically identical in the input and have the same
`C[*]` RESP caps, but their immediate left/right CU identities may differ at the
edges of the eligible block.  Therefore the implementation should not blindly
assume all branch indices share one typing model unless the canonical
neighborhood audit proves they are equivalent.

## 2026-08-14: Goal Resume Caveat

The user attempted to resume the system181 goal, but the active `/goal resume`
context pointed back to the older `goal_20260812_0.md` Polymatic styrenic
benchmark objective.  Therefore `/goal resume` in this thread does not currently
target `goal_20260814_0.md`.

Recommended action: explicitly replace the active goal with a system181-specific
objective if continuing this task in `/goal` mode.  The replacement should refer
to `goal_20260814_0.md` and include the newly agreed architecture:

```text
RESP remains CU/state-level.
Ordinary atom typing uses CRU_start-CRU_normal-CRU_end.
Crosslinked atom typing uses:
  CRU_start-branch_CRU_normal-CRU_end / XLINK /
  CRU_start-branch_CRU_normal-CRU_end
Atom types are projected back onto CU-state RTP templates.
Then continue force-field/specbond generation, 2D membrane all-atom build,
pdb2gmx, cleanup, and final QC.
```

## 2026-08-14: System181 RESP Practical Settings

During the system181 RESP production run, the user noted that ORCA geometry
optimization can take a long time for this class of model, especially for large
charged side-chain or crosslinked fragments.  This is acceptable if the SCF and
geometry optimization continue to progress without errors.

For future script revisions, the ORCA quantum-chemistry level should be exposed
as a CLI/config option and recorded in the audit files.  For large system181-like
RESP fragments, `6-31G(d,p)` should be supported as a practical basis-set choice
to reduce cost while still generating auditable RESP inputs.  The audit should
record the functional, basis set, solvent model, ORCA version, nprocs, and
whether optimization, frequency analysis, and RESP charge generation completed.

The residue-state design should also avoid generating unnecessary RESP states:
for an ordered CRU, only the leftmost CU can have a start residue state and only
the rightmost CU can have an end residue state.  For system181 specifically,
`CU0_START` and `CU9_END` are the only terminal CU states; CU1-CU8 are chemically
equivalent normal vinylpyridine-like CUs when they share the same CU SMILES,
charge, and directional RESP caps.

## 2026-08-14: System181 Sulfonate Oxygen Equivalence

For the sulfonate group in system181, the three oxygen atoms bonded to sulfur
should be treated as chemically equivalent unless a user explicitly overrides
the equivalence constraints. In the current generated package, the atom names
are `O01/O02/O03`. The projected GROMACS atom type names are position-specific
names such as `1S5_031/1S5_032/1S5_033` or `1R5_030/1R5_031/1R5_032`, so the
literal type-name strings are not identical. However, their nonbonded parameters
are identical and their bonded class is `OY`; the RESP equivalence audit also
places `CU0_CU_O1 CU0_CU_O2 CU0_CU_O3` in the same retained equivalence group.
Therefore they are equivalent at the force-field-parameter and RESP-charge
levels even though the current generated names are position-specific.

## 2026-08-15: System181 Crosslinked RESP Charge Check

The system181 crosslinked RESP model was checked directly from the ORCA input
file. `branch_state_003_resp.inp` contains:

```text
* xyzfile 2 1 branch_state_003_resp.xyz
```

Therefore the quantum-chemistry model for the crosslinked branch/linker/branch
fragment is set to total charge `+2` and spin multiplicity `1`, matching the
intended `crosslinker_charge = +2` constraint.  A workflow improvement is still
needed: the generated model graph/audit should explicitly record model charge
and multiplicity, instead of requiring inspection of the ORCA input file.

## 2026-08-15: Dry Gate Before Annealing Gate

The active goal was clarified into two ordered stages. Stage 1 must first
complete dry 2D membrane construction, charge neutralization, topology/specbond
checks, cleanup, final EM, and final QC for system181, 271, and 361. Stage 2
starts only after all three dry gates pass, and then performs annealing,
high-temperature relaxation, in-plane density/crosslink/thickness uniformity
QC, final EM, and final post-anneal geometry QC.

The 271 and 361 dry gates were completed with 240 Cl- counterions for 120
crosslinks. Both systems passed neutralized `grompp`, final EM, and final QC
with `missing_params=0`, `bond_fail=0`, `piercing=0`, and `angle_fail=0`.

Stage 2 uncovered an important MD-preparation issue. GROMACS MD with
`periodic-molecules=yes` caused segmentation faults for the dry membrane
systems. Turning `periodic-molecules` off allowed MD to run, but 271/361 also
needed bonded-image repair before MD because some directly stored coordinates
had listed nonbonded pairs far apart even though MIC bond QC was clean. The
working Stage 2 protocol is therefore:

```text
dry final structure
-> bonded-image repair when needed, wrapping xy only
-> MD with periodic-molecules = no
-> 5 ps anneal, 300 -> 600 -> 300 K, dt = 0.5 fs
-> 10 ps high-T relaxation at 600 K, dt = 0.5 fs
-> final steepest-descent EM
-> final QC and 5x5 xy/thickness/crosslink uniformity metrics
```

Final Stage 2 accepted results:

- system181: accepted, post-anneal Fmax `364.87744`, `bond_fail=0`,
  `piercing=0`, `angle_fail=0`;
- system271: accepted, post-anneal Fmax `341.96991`, `bond_fail=0`,
  `piercing=0`, `angle_fail=0`;
- system361: accepted, post-anneal Fmax `381.12134`, `bond_fail=0`,
  `piercing=0`, `angle_fail=0`.

The aggregate audit files are:

- `xpoly_mainline_20260718/runs/stage2_dry_and_anneal_summary_20260815.json`
- `xpoly_mainline_20260718/runs/stage2_dry_and_anneal_summary_20260815.csv`

GPU execution was attempted earlier for EM, but the current execution
environment did not expose a GPU to GROMACS. The production-preparation MD/EM
validation therefore used CPU GROMACS. The Stage 2 runner now uses a fixed
anneal seed for future reproducibility.

2026-08-15 clarification after rechecking completion status:

The Stage 2 runs were short validation/preparation runs, not long production
annealing. The GROMACS logs show `anneal.mdp` used `nsteps = 10000` and
`dt = 0.0005 ps` (5 ps), and `highT_relax.mdp` used `nsteps = 20000` and
`dt = 0.0005 ps` (10 ps). The CPU-only GROMACS logs reported about
17-27 ns/day, so these short runs can finish quickly on CPU.

The completed status should therefore be interpreted as:

- dry 2D membrane build, neutralization, cleanup, `grompp`, final EM, and final
  geometry QC passed for systems 181, 271, and 361;
- short anneal/high-T-relax/final-EM validation also ran and produced accepted
  final geometry QC for systems 181, 271, and 361;
- uniformity metrics were computed and recorded, but no hard numerical
  acceptance threshold for "good membrane uniformity" was defined yet.

If future goals require production-grade uniformity, the goal file should add
explicit acceptance thresholds for xy density CV, crosslink distribution CV,
thickness CV, and a longer annealing/high-temperature relaxation protocol.

2026-08-15 discussion: use the original 2D-membrane scripts as the template for
formal dry-membrane annealing.

The folder `Algorithms_for_building_2D_membrane/` does contain a stronger
annealing protocol than the short Stage 2 validation currently used in
`xpoly_mainline_20260718`. The relevant reference is `make_dry_membrane.sh`,
which performs:

```text
crosslinked dry structure
-> z adjustment / z centering
-> InterMol conversion to LAMMPS
-> LAMMPS soft relaxation with z walls
   pair_style soft 1.0
   pair_coeff * * 5.0
   minimize 1e-8 1e-8 10000 10000
   velocity all create 1000.0 4928459
   fix npt temp 1000.0 1000.0 100 x 1.0 1.0 1000 y 1.0 1.0 1000 couple xy
   run 200000
   minimize 1e-8 1e-8 10000 10000
-> convert back to GROMACS
-> GROMACS EM
-> GROMACS multi-cycle simulated annealing
```

The original GROMACS annealing reference uses `pbc = xy`, two z walls,
semiisotropic pressure coupling with zero z compressibility, `dt = 0.001 ps`,
`nsteps = 11000000`, and annealing points:

```text
time ps: 0 2000 3000 5000 6000 8000 9000 11000
temp K : 300 1500 1500 300 300 1500 1500 300
```

For the mainline workflow, the next production-preparation stage should be
implemented as a separate, opt-in "formal annealing" step rather than replacing
the existing short validation. The short validation remains useful for fast
debugging; formal annealing should use the original 2D-membrane settings as the
default template and then run final EM plus final geometry and uniformity QC.

2026-08-15 discussion: dry 2D crosslink handoff from another Codex dialogue.

The handoff folder `dry_2d_crosslink_script_handoff_20260815/` was checked.
It confirms that the current authoritative dry 2D membrane builder is the
single script `make_dry_membrane.sh` copied from
`crosslink_and_one_side_swelling_3/make_dry_membrane.sh`; the helper Python
programs are embedded as base64 payloads and materialized at runtime. Therefore
future mainline integration should treat that script and its documented
configuration as the reference, rather than editing old external helper copies.

Important defaults from the handoff:

- `XLINK_PBC_DIMENSIONS=xy` and `XLINK_DOUBLE_Z_BEFORE_XLINK=0`, so crosslink
  selection is periodic in x/y but not through z;
- `DIRECT_XLINK_FROM_FIRST_ANNEALING=1`, so crosslinking starts from the first
  annealed dry uncrosslinked membrane;
- raw crosslink search uses 12 trials by default, parallelized over available
  CPU IDs from `CPU_CORES`;
- topology/specbond validation requires `missing=0` before relaxation;
- LAMMPS soft relaxation uses z walls, 1000 K `xy`-coupled NPT for 200000 steps,
  and finite retry limits;
- GROMACS post-relaxation includes EM, formal annealing, and dry-membrane QC;
- final candidate selection requires at least three successful candidates by
  default and applies hard topology/spatial/uniformity gates before Pareto
  selection.

This confirms that the current xpoly short validation should not be confused
with the original formal dry-membrane production-preparation workflow.

2026-08-15 discussion: new goal for integrating dry 2D membrane construction
before xpoly cleanup.

The agreed next goal is not to start only from an already cleaned crosslinked
structure. Instead, after RTP/force-field/specbond files are prepared, xpoly
should incorporate the important front-half logic of the dry 2D membrane
builder:

```text
generated RTP/force-field/specbond package
-> build dry uncrosslinked chains in a 2D membrane box
-> first dry relaxation of the uncrosslinked dry film
-> generate topology-aware and 2D-aware balanced crosslink candidates
-> insert crosslinkers and build topology with xpoly's generalized chemistry layer
-> pre-relaxation QC
-> xpoly structural cleanup loop
-> final dry geometry QC
```

The old dry-builder should be used as the reference for 2D membrane geometry,
xy-only periodic crosslink selection, no z-boundary crosslinks, balanced
candidate generation, and candidate audits. Structural problems such as overlap,
bond fail, angle fail, and piercing should still be handled by the current
xpoly cleanup loop rather than by blindly reverting to the old fixed LAMMPS
soft-NPT route.

A new goal file was written:

```text
goal_20260815_1.md
```

It targets systems 181, 271, and 361 using their already generated RTP files
and writes new outputs under `xpoly_mainline_20260718/runs/dry2d_integrated_20260815_1/`.

2026-08-15 implementation note during `goal_20260815_1`.

The dry2d integrated front-end now stages only the required RTP/force-field
artifacts from the existing 181/271/361 packages, builds deterministic dry
uncrosslinked membranes, generates xy-only/no-z-PBC balanced crosslink
candidates, inserts 120 crosslinkers, and runs a CU-state topology/specbond
gate. The topology gate discovers each package's generated force-field
directory (`10Q5_SYSTEM181.ff`, `10Q5_271.ff`, or `10Q5_361.ff`) instead of
assuming a fixed force-field name. For all three systems tested so far,
`pdb2gmx` and `grompp` pass with `missing_params=0`, and the 240 expected
special bonds are all written.

Counterion handling should occur after the covalent-network LAMMPS/InterMol
cleanup, not before it. InterMol does not parse the standalone `CL` molecule
type in the GROMACS topology. Therefore the validated order should be:

```text
raw covalent crosslinked network
-> pdb2gmx/specbond/parameter probe
-> pre-relaxation QC on covalent network
-> xpoly cleanup loop on covalent network
-> add 240 CL counterions for 120 +2 crosslinkers
-> neutral GROMACS final EM
-> final geometry QC on the neutral CL240 system
```

The module-provided LAMMPS command currently fails in this session because
`lmp` cannot load `libfcs4fortran.so.0`. The conda environment
`.conda_lammps_cpu` contains a working LAMMPS executable, and its `mpiexec`
works when run outside the sandbox. The dry2d CLI was therefore extended with
`--lammps-command` and `--mpiexec-command` so this goal can explicitly use:

```text
--lammps-command .conda_lammps_cpu/bin/lmp
--mpiexec-command .conda_lammps_cpu/bin/mpiexec
```

The goal was also extended to include the formal post-crosslink production
preparation from the dry 2D membrane handoff: GROMACS EM, 11 ns multi-cycle
simulated annealing (`dt=0.001 ps`, `nsteps=11000000`, 300/1500 K schedule),
post-annealing dry membrane QC, hard-gated multi-candidate selection, Pareto
ranking, and final output under `make_membrane_crosslinked/`.

2026-08-16 implementation note during `goal_20260815_1`.

The dry2d selector was strengthened to match the formal dry-builder candidate
hard gates more closely. The old integrated selector paired only adjacent
chains, giving five chain pairs with 24 links each. That was enough for early
geometry smoke tests but incompatible with the formal gates
`chain_pair_coverage >= 40`, `min_partner_degree >= 7`, and
`chain_pair_max <= 5`. The selector now distributes 120 links over all 45
chain pairs for 10 chains, preserves exact 24 endpoints per chain, and writes
dry-builder-compatible `xlink_selection_report.csv` and
`xlink_balance_summary.csv` files. Plan-level tests for systems 181, 271, and
361 give `chain_pair_coverage=45`, `min_partner_degree=9`, and
`chain_pair_max=5`.

The all-atom raw builder was also changed from a long straight-chain temporary
geometry to a folded serpentine dry-chain geometry. This reduces the raw
distance between crosslink endpoints while preserving local chain continuity.
The linker insertion step now searches endpoint directions around the target
branch atoms and records `non_target_branch_clearance_A`, so that a linker
endpoint is less likely to fall within the specbond capture radius of a
non-target branch atom.

The pdb2gmx/specbond audit was made stricter. It no longer only checks that all
expected special bonds are present. It also checks that no extra bonds were
written between the expected polymer endpoint atom set and expected linker
endpoint atom set, and that each endpoint has exactly one endpoint-linker bond.
This caught a real false positive: before the stricter check, pdb2gmx could
write 240/240 expected bonds but also write extra endpoint bonds, which then
created missing angle/RB-dihedral parameters in grompp. After the selector,
folded geometry, and endpoint-direction search updates, topology probes for
181, 271, and 361 pass with:

```text
pdb2gmx_returncode = 0
grompp_returncode = 0
missing_params = 0
expected special bonds matched = 240/240
extra_endpoint_bonds = 0
raw topology charge = +240 e
```

The dry2d CLI now has formal dry-stage controls:

```text
--execute-formal-annealing
--min-successful-candidates
```

The formal annealing runner writes the 11 ns dry-membrane annealing MDP from
the handoff workflow and, when execution is enabled, performs:

```text
center neutral final gro along z
-> GROMACS pre-annealing EM
-> 11 ns GROMACS annealing
-> post-annealing EM
-> xpoly geometry QC
-> dry_membrane_qc_v5-style membrane uniformity scoring
-> hard-gated final candidate selection
```

The current integrated path still produces only one formal candidate per
system. Therefore final dry-stage selection intentionally remains strict: with
the default `--min-successful-candidates 3`, a single clean candidate is not
accepted as a completed production dry membrane.

Runtime note: an attempted cleanup probe for the new selector required running
GROMACS plus the conda LAMMPS executable outside the sandbox. The approval
channel failed before completion, so the cleanup run was not executed. The next
run should explicitly allow the same command again before testing
`--execute-cleanup` and `--execute-formal-annealing`.

2026-08-16 cleanup runtime diagnosis.

The refreshed dry2d 181 cleanup probe exposed a LAMMPS domain-decomposition
failure rather than a topology or missing-parameter failure. The 8-rank MPI run
stopped during LAMMPS image checking with `Bond atom missing in image check`.
Running the exact same InterMol-generated LAMMPS input serially completed the
soft minimization/NVE-limit/minimization sequence. The input still warns about
inconsistent image flags and bonded extents larger than half the box, but the
serial run can relax those extreme initial geometries instead of failing before
cleanup starts.

Therefore the xpoly aromatic cleanup reference settings now use 1 LAMMPS rank
for the initial soft cleanup stage. This is intentionally conservative: the
early raw dry-film structure can contain very long bonded extents, and serial
LAMMPS avoids subdomain communication failures. Later GROMACS stages and any
longer annealing/production-like relaxation can still use parallel CPU/GPU
resources after the structure has been geometrically stabilized.

2026-08-16 dry2d first-relaxation and candidate-variant update.

The integrated dry2d workflow no longer treats first dry relaxation only as a
placeholder when real cleanup or formal annealing is requested. A new execution
path can run the uncrosslinked dry membrane through:

```text
uncrosslinked_dry_membrane.pdb
-> pdb2gmx with the generated CU-state force field
-> GROMACS first dry EM
-> short debug anneal
-> post-anneal EM
```

The stage writes `first_dry_relaxation_audit.json` with the PDB2GMX command,
EM/anneal/post-EM audit records, and relaxed structure/topology paths. A
`--skip-first-relaxation` CLI flag exists only for debugging; when cleanup or
formal annealing is requested, first dry relaxation is executed by default.

The selector/raw membrane builder also now accepts a deterministic
`candidate_index`. Candidate indices 0, 1, and 2 were checked in static probes:
all keep `chain_pair_coverage=45`, `min_partner_degree=9`, and
`chain_pair_max=5`, but choose different endpoint mappings. This gives the
formal dry-stage selection a real way to generate multiple candidate networks
instead of repeating the same deterministic structure. The current CLI exposes
this as:

```text
dry2d-integrated --candidate-index N
```

The current implementation still needs the external GROMACS/LAMMPS execution
approval to validate the first-relaxed, topology-clean, cleanup-clean, and
formal-annealed candidates.

The dry2d CLI was further extended with a candidate-set mode:

```text
dry2d-integrated --candidate-count 3
```

In this mode, each system writes independent candidate packages such as:

```text
system181/candidates/candidate_00/package/
system181/candidates/candidate_01/package/
system181/candidates/candidate_02/package/
```

Each candidate can run the full per-candidate workflow. A system-level
`candidate_set_hard_gate_scores.csv` and `candidate_set_pareto_selection.json`
then aggregate the accepted candidates, require the configured minimum number
of successful candidates, and copy the selected candidate package to the
system-level `make_membrane_crosslinked/`. Static probes confirmed the directory
layout and audit generation for 181 with three candidates; the probes remain
unaccepted only because topology, cleanup, formal annealing, and final QC were
not executed.

2026-08-16 dry2d selector geometry blocker and repair direction.

The 181 integrated dry2d probes showed that topology and force-field generation
are not the current limiting step. With CPU first-dry relaxation enabled,
`pdb2gmx`/`grompp` can pass with `missing_params=0`, and the newly added
pdb2gmx-facing endpoint reimaging moves all 240 linker endpoints to their
intended polymer targets with a maximum direct endpoint distance of about
1.53 A. This mirrors the historical dry-builder
`reimage_crosslink_endpoints_for_pdb2gmx` idea and avoids false specbond misses
for xy-PBC crosslinks.

The remaining blocker is upstream geometry selection. The previous selector
could satisfy chain-pair topology gates by falling back to very long endpoint
pairs. Those candidates then stretched XLK internal bonds to tens or hundreds
of Angstroms before cleanup. This is not a reasonable cleanup input. The
selector now records both direct and xy-PBC endpoint distances and treats
`24 <= xy_pbc_endpoint_distance_A <= 48` as a hard acceptance condition for a
candidate plan.

Several seed geometries were tested for 181:

```text
stripe seed: first dry passes, but only about 20/45 chain pairs have usable
             xy-PBC endpoint opportunities.
mixed radius 22 A: first dry passes, but only about 30/45 chain pairs have
                   enough usable endpoint opportunities.
mixed radius 6 A, z step 1.5 A: first dry passes and improves coverage to
                                about 36/45, but still cannot satisfy the
                                40+ hard-gate target without long-link fallback.
mixed radius 2 A or tighter: first dry EM fails due excessive initial overlap.
```

Conclusion: hand-tuning deterministic chain origins is not enough. The next
implementation should either port the historical dry-builder random
insert-molecules/minimum-distance placement logic into xpoly, or run a formal
historical first-dry annealing stage from a stable seed before crosslink
selection. The old dry-builder used random insertion into a fixed xy box,
followed by EM and an 11 ns annealing schedule, then selected crosslinks from
the first-annealed dry structure. The current short debug first relaxation is
useful for smoke tests but is not guaranteed to produce a sufficiently mixed
2D dry membrane source.

Implementation guard added after this diagnosis: rejected selector plans no
longer raise an uncaught exception and no longer proceed to raw all-atom
crosslinker insertion. `run_one_system` now writes a blocked
`system181_full_raw_build_audit.json`, skips topology, and marks cleanup as
blocked when the selector plan fails. This keeps multi-candidate searches from
being interrupted by a single geometrically invalid candidate.

2026-08-16 dry2d cleanup blocker: final GROMACS EM can reintroduce local
bond/ring defects.

The current integrated 181 probe has moved beyond RTP/specbond/parameter gates:
the run can build the raw 2D crosslinked structure, pass `pdb2gmx`/`grompp`,
and use angle-aware InterMol/LAMMPS soft relaxation to reach a clean pre-final
geometry (`bond_fail=0`, `piercing=0`, `missing_params=0`). The main blocker is
now the final ordinary GROMACS EM stability check.

Two local failure modes were isolated:

1. Some crosslinker `O(H)-C-O` motifs collapse during ordinary GROMACS EM due
   to explicit 1-4 `HO...OS` pairs. A topology filter was added to remove those
   local `H-O-C-O` `HO...OS` pairs. In the 181 topology it removes 240 pairs
   (120 crosslinkers x 2 ends). This is recorded as a topology audit rather
   than a silent edit.

2. A backbone atom attached to an aromatic/heteroaromatic ring can be placed on
   the inside of the ring polygon. In the concrete 181 probe, atom C91 was only
   about 0.53 A from the ring center; after LAMMPS soft this produced a
   `C91-C98` bond-through-ring defect plus large `C91-C92-C97` angle error.
   A new experimental repair script was added:

```text
pe_cc_smoke/experimental_place_ring_anchor_outside.py
```

It detects a piercing whose endpoint is an aromatic substituent anchor, moves
that anchor to the outward radial side of the ipso ring atom, and moves only a
shallow local neighborhood with decaying weights. On the diagnosed 181 local
defect, this followed by angle-aware LAMMPS soft restored `bond_fail=0` and
`piercing=0`, with no angle failures.

However, final GROMACS L-BFGS can still reintroduce a different local defect:
in the current 181 probe it stretched XLK `CX4-OX3` to about 2.83 A and drove
that bond through a nearby N04 ring. A small-step steepest-descent final EM was
tested from the clean LAMMPS output, but it remained too slow and oscillatory
around the XLK OX3 force hotspot (`Fmax` stayed near 10^4 after thousands of
steps), so it should not become the default solution.

Current status: the dry2d workflow is mainly blocked at the final
post-LAMMPS GROMACS EM stability stage, not at chemistry input, RTP generation,
specbond, or initial LAMMPS cleanup. The next repair direction should focus on
XLK local force-field/topology behavior during GROMACS EM and/or a more
targeted final-EM recovery that handles `piercing + bond_fail` together instead
of applying the old whole-ring guided move first.

### 2026-08-16 21:59 CST - neutralized final-EM probe

An isolated final GROMACS L-BFGS probe was run after adding the expected 240
`Cl-` counterions to the 181 clean LAMMPS-soft structure. The system was
therefore neutral during `grompp` and final EM. L-BFGS eventually converged to
`Fmax = 477.8`, but final geometry QC still failed:

- `missing_params = 0`
- `bond_fail_count = 7`
- `angle_fail_count = 0`
- `piercing_count = 1`

The dominant failure is the same local class as before: `XLK1541 CX4-OX3`
was stretched to 2.82 A versus a 1.41 A equilibrium bond, and the same bond
pierced the nearby `N04` aromatic/heteroaromatic ring. This shows that the
current blocker is not simply the absence of counterions; neutralization should
still be incorporated into the formal dry workflow, but the unresolved issue is
final ordinary GROMACS EM recreating a local `XLK` long-bond/piercing defect.

### 2026-08-16 22:10 CST - LAMMPS MPI and failed final-state recovery probe

LAMMPS MPI can run on 8 cores only outside the Codex sandbox. Inside the
sandbox, `mpirun -np 8` fails at the PMIx/UCX socket layer. With escalation,
the conda MPICH-backed LAMMPS command ran with an explicit `4 by 2 by 1 MPI
processor grid`, confirming true 8-rank execution. A bug in the smoke-profile
LAMMPS input was fixed: when angle terms are written to the data file, the
input must declare `angle_style harmonic` before `read_data`.

An isolated recovery probe was then tested from the neutralized final GROMACS
EM failure:

```text
neutral_lbfgs.gro
-> push pierced N04 ring outward
-> remove Cl- only for LAMMPS-network recovery probe
-> angle-aware LAMMPS soft, 8 MPI ranks
-> collect to neutral_pushring_soft_min.gro
-> QC against topol_noions.top
```

The push-ring step alone removed the single piercing, but left long bonds. The
subsequent LAMMPS soft run was not acceptable as a direct final-state recovery:

- `piercing_count = 0`
- `missing_params = 0`
- `bond_fail_count = 4581`
- `angle_fail_count = 4`

This means the naive strategy "repair a final-EM failure by moving the pierced
ring and then running the current soft profile" should not be integrated as-is.
The next direction should either repair the risky geometry before final
GROMACS EM, or make a more local/constrained final recovery that does not let
the broad soft-pair stage distort thousands of ordinary backbone bonds.

### 2026-08-16 22:45 CST - final-guided recovery patch probe

The final-guided recovery logic was changed so that a final GROMACS EM failure
with both `bond_fail > 0` and `piercing > 0` first applies guided bond-squeeze
recovery to the pre-EM clean structure, instead of prioritizing a whole-ring
move. A one-sample 181 probe showed that this local recovery is geometrically
stable:

- initial pre-EM InterMol/LAMMPS-soft structure: `bond_fail = 0`,
  `piercing = 0`
- final GROMACS L-BFGS: converged with `Fmax < 500`, but recreated the same
  local `XLK1541 CX4-OX3` long-bond/piercing defect
- guided bond-squeeze recovery from the pre-EM clean structure:
  `missing_params = 0`, `bond_fail = 0`, `piercing = 0`,
  `max_abs_delta_A = 0.0948`
- repeating ordinary final GROMACS L-BFGS from that recovered clean structure
  again recreated the same bad final geometry

This means the geometry repair itself can recover a clean dry structure, but a
plain final L-BFGS acceptance loop can deterministically reintroduce the same
local defect. The next implementation should record this as a distinct
`post_em_guided_recovered_geometry` state rather than silently claiming the
ordinary final EM structure is clean. The final dry workflow should then either
use this recovered clean structure for the next annealing/validation stage, or
add a stronger local final-EM stabilization method that prevents GROMACS EM
from recreating the defect.

### 2026-08-16 22:58 CST - post-EM guided recovery endpoint and formal dry QC status

`pe_cc_smoke/run_pushring_intermol_soft_loop.py` now has an explicit
`--accept-post-em-guided-recovery` option. With this option enabled, the runner
does not pretend that the ordinary final EM geometry is clean. Instead, if
ordinary final EM force-converges but recreates a local QC defect, and a guided
recovery from the pre-EM clean structure restores `missing_params = 0`,
`bond_fail = 0`, and `piercing = 0`, the output is accepted under the distinct
audit label:

```text
post_em_guided_recovered_geometry:<recovery_kind>
```

An isolated 181 probe accepted this way:

- final EM: `Fmax = 494.3`, but `bond_fail = 7`, `piercing = 1`
- post-EM guided bond-squeeze recovery: `missing_params = 0`,
  `bond_fail = 0`, `piercing = 0`, `max_abs_delta_A = 0.2375`
- accepted endpoint:
  `postem_accept_probe_final_em_recovery_guided_bond_squeeze.gro`

This probe was run on the no-ion isolated sample topology and is therefore only
a logic test, not the formal final membrane evidence. The formal integrated
181/271/361 outputs already have neutralized final dry geometry QC files with
240 `Cl-` counterions:

- 181: `Fmax = 84.91`, `missing_params = 0`, `bond_fail = 0`,
  `angle_fail = 0`, `piercing = 0`
- 271: `Fmax = 98.86`, `missing_params = 0`, `bond_fail = 0`,
  `angle_fail = 0`, `piercing = 0`
- 361: `Fmax = 88.81`, `missing_params = 0`, `bond_fail = 0`,
  `angle_fail = 0`, `piercing = 0`

The current remaining work for `goal_20260815_1` is therefore no longer the
basic dry geometry cleanup of the three systems. The remaining gates are the
formal dry-membrane production steps requested later in the goal discussion:
first dry relaxation audit consistency, post-crosslink GROMACS annealing,
post-annealing membrane QC, hard-gate/Pareto final candidate selection, and
copying the selected result into `make_membrane_crosslinked/`.

### 2026-08-16 23:20 CST - LAMMPS multi-core runtime clarification

The current machine can run LAMMPS with multiple CPU cores, but the MPI runtime
cannot be launched from the restricted Codex sandbox.  Inside the sandbox,
`mpirun -np 8` fails at the PMIx/UCX socket/communication layer.  When the
command is executed outside the sandbox with the conda MPICH-backed LAMMPS
runtime, LAMMPS reports an 8-rank decomposition such as:

```text
4 by 2 by 1 MPI processor grid
```

Therefore the correct runtime policy for cleanup or dry2d integrated stages is
to pass explicit LAMMPS/MPI commands, for example:

```text
--lammps-command .conda_lammps_cpu/bin/lmp
--mpiexec-command .conda_lammps_cpu/bin/mpiexec
```

and execute those stages outside the sandbox when MPI is required.  GROMACS EM
can still use its separate GPU/CPU options such as `-nb gpu -pme cpu -bonded
cpu` where the current machine permits GPU access.

### 2026-08-16 23:27 CST - first dry relaxation gate completed

The integrated dry2d resume logic was fixed so that existing candidate files,
successful `pdb2gmx`/topology evidence, counterion-neutralized final QC, and
existing cleanup results can be reused rather than invalidated by a later
plan-only selector refresh.  A no-MD summary check then showed that
selector/raw/topology/counterion/pre-QC/final-QC gates are no longer the
blockers for systems 181, 271, and 361.

The first dry relaxation stage was then executed with GROMACS for all three
systems.  This stage is a short uncrosslinked dry-film EM -> 5 ps anneal ->
post-EM sequence, not the formal 11 ns post-crosslink annealing.  All three
systems passed this gate:

- 181: `first_dry_relaxation.accepted = true`
- 271: `first_dry_relaxation.accepted = true`
- 361: `first_dry_relaxation.accepted = true`

After this, the remaining required gates for the current goal are:

- formal 11 ns post-crosslink GROMACS annealing
- post-annealing dry membrane QC
- final hard-gate/Pareto candidate selection
- copying selected outputs into `make_membrane_crosslinked/`

### 2026-08-16 23:55 CST - formal annealing GPU-all clarification

The formal 11 ns post-crosslink annealing stage should use the explicit GPU
offload policy that works on this machine:

```text
gmx mdrun ... -nb gpu -pme gpu -bonded gpu
```

This is different from the short first-dry relaxation stage, whose mdp uses
cut-off electrostatics and therefore cannot use `-pme gpu`.  The integrated
workflow should apply GPU-all offload only to the formal PME annealing stage.

For system 181, GPU-all offload changed the estimated runtime from many days
to hours, but the long run hit a GROMACS/CUDA 700 illegal-memory-access failure
after several hundred ps.  A separate `-ntomp 12` + `-noappend` probe advanced
from the existing checkpoint and wrote a newer checkpoint before failing.  This
suggests that the next production runner should be checkpoint-driven and
segmented: keep `-nb gpu -pme gpu -bonded gpu`, run in restartable pieces, and
continue whenever the checkpoint/step advances instead of treating the first
CUDA failure as a final workflow failure.

### 2026-08-17 00:15 CST - formal annealing mdp corrected to original dry script

A later check showed that the initial `xpoly_mainline` formal annealing mdp was
not identical to the original 2D dry-membrane workflow.  The simplified mdp had
`pcoupl = no`, `constraints = none`, `rlist = 1.2`, and lacked the original
vdW shift/dispersion settings.  The original post-crosslink dry-membrane
annealing block uses:

- `pcoupl = Berendsen`
- `pcoupltype = semiisotropic`
- `compressibility = 4.5e-5 0.0`
- `ref_p = 100.0 0.0`
- `constraints = h-bonds`
- `constraint_algorithm = lincs`
- `rlist = 1.5`
- `vdw-modifier = Potential-shift-Verlet`
- `DispCorr = EnerPres`
- `pbc = xy`, `ewald-geometry = 3dc`, two z walls, and
  `periodic_molecules = yes`

The mainline formal annealing writer was updated to mirror this original
post-crosslink dry-membrane mdp.  A GROMACS `grompp` check passed for system
181 with only the expected Berendsen barostat warning.  Since the old
checkpoints were generated using the simplified mdp, the segmented runner now
backs up stale checkpoints when the annealing mdp hash changes and restarts the
formal annealing from `formal_pre_em.gro`.

After this correction, system 181 advanced cleanly through the first two
segments from 0 to 384 ps with GPU-all offload.  Later segments still showed
frequent CUDA 700 exits, but checkpoints continued to advance.  A probe using
`-update cpu` avoided the GPU-update path but produced many LINCS warnings and
failed with `Too many LINCS warnings`; the relative constraint deviations were
small, but many constrained H bonds rotated more than 30 degrees.  Therefore
`-update cpu` is not a safe automatic fallback without additional validation.
The next diagnostic step is to extract a frame near the current checkpoint and
run the existing bond/angle/piercing QC to determine whether the structure has
become geometrically bad or whether the instability is mainly an annealing-mdp
/ GROMACS runtime issue.


### 2026-08-17 00:07 CST - formal annealing fault count for system 181

The system 181 formal annealing directory was checked after the interrupted
run.  No active `gmx mdrun` process was still running.  The segmented audit
contains 14 recorded segments: 2 segments returned normally and 12 segments
returned with `CUDA error #700` / illegal memory access.  All 14 recorded
segments nevertheless advanced the checkpoint, reaching about 640.7 ps.
A partial segment 15 output exists but was not written into the audit because
the diagnostic run was interrupted.

Conclusion: the current formal annealing stage is not production-clean.  It is
not a simple immediate crash, because checkpoints advance, but the CUDA 700
frequency is too high to treat the run as reliable.  The next required check is
to extract the latest available frame and run bond/angle/piercing QC before
deciding whether to change runtime offload, timestep, constraints, or the
pre-annealing relaxation protocol.


### 2026-08-17 00:25 CST - system 181 annealing frame QC and runner recovery policy

Two system 181 formal-annealing frames were extracted for diagnosis.  The
valid checkpoint is at about 640.7 ps; the extracted 640 ps frame passed the
current geometry QC with `missing_param_count=0`, `bond_fail=0`,
`piercing_count=0`, and `angle_fail=0`.  A 645 ps frame from the interrupted
partial segment still had no piercing or bond failures but showed one local
angle failure in an XLK O-C-H/O-H environment.  Therefore the strongest
evidence so far is that the valid checkpoint structure has not developed the
long-bond or ring-piercing pathologies that xpoly was designed to repair.

Short isolated runtime probes from the same 640.7 ps checkpoint showed that
GPU-all and GPU-nonbonded/GPU-PME/CPU-bonded modes can advance normally for a
short interval, while CPU-only quickly produced many LINCS warnings.  Therefore
CPU-only or `-update cpu` should not be used as an automatic fallback for this
system without further validation.

The formal annealing runner was updated so that nonzero `mdrun` exits caused by
CUDA shutdown/runtime faults are recorded but do not automatically discard
valid checkpoint progress.  The runner still does not count an intermediate
checkpoint as completion: it parses the mdp target time and only permits
checkpoint-to-GRO recovery after the checkpoint reaches the documented 11 ns
target.  Final acceptance still requires the recovered/normal final GRO to pass
post-annealing EM and geometry/uniformity QC.


### 2026-08-17 00:21 CST - collected system181 GRO structures for visual inspection

All generated system181 GRO structures under the current dry2d integrated run
were copied, without moving or overwriting originals, into:

`xpoly_mainline_20260718/runs/dry2d_integrated_20260815_1/system181_gro_collection_20260817/`

The collection contains 30 workflow-generated GRO files plus `manifest.json`
and `manifest.tsv` with source paths, byte counts, and SHA-256 checksums.
Three force-field built-in example GRO files under `generated_forcefield/`
(`glucose.gro`, `spc216.gro`, `tip4p.gro`) were intentionally excluded and
recorded in the manifest as non-system181 generated structures.


### 2026-08-17 00:24 CST - membrane-aware visual geometry QC and xy-unwrapped copies

The system181 visual inspection issue led to a QC refinement.  The old bond QC
uses 3D minimum-image distances, which is appropriate for many bulk checks but
can hide whether a membrane structure contains visually long direct bonds.  For
2D membranes, xy-periodic cross-boundary bonds are allowed, while z-boundary
crosslinks are not.

A new `xpoly_mainline.membrane_geometry_qc` module was added.  It audits:

- direct bond length versus xy-MIC bond length;
- direct z bond displacement, with z treated as non-periodic;
- out-of-box atoms;
- graph-detected six-member aromatic/pyridyl ring planarity, independent of
  whether GROMACS expanded improper macros in `topol.top`;
- separate `visual_cross_box_bond_count` for xy periodic display artifacts.

The hard membrane geometry acceptance allows xy visual cross-box bonds but
requires no z-crossing direct bonds, no out-of-box atoms, and no ring-planarity
failures.  This avoids treating normal xy membrane periodicity as a structural
failure while still catching z membrane artifacts and missing ring-planarity
checks.

For visual inspection, 30 system181 workflow-generated GRO files were also
converted into xy-unwrapped visualization copies under:

`xpoly_mainline_20260718/runs/dry2d_integrated_20260815_1/system181_gro_collection_20260817/xy_unwrapped_for_visualization/`

These are explicitly visualization-only copies; production coordinates remain
the original periodic GRO files.


### 2026-08-17 00:34 CST - staged system181 structures before formal annealing

For manual visual inspection of the system181 dry 2D membrane construction
path, a smaller stage-ordered collection was created at:

`xpoly_mainline_20260718/runs/dry2d_integrated_20260815_1/system181_pre_formal_anneal_stage_structures_20260817/`

This collection covers the path from dry empty-box insertion through the
structure immediately before the long formal simulated annealing.  It includes
the uncrosslinked pdb2gmx/first-EM/first-dry-anneal/post-EM structures, the raw
crosslinked insertion reference, pdb2gmx/specbond output, cleanup-loop stage
outputs, counterion insertion/final EM outputs, and the pre-formal-annealing
centered/pre-EM structures.  Formal annealing trajectory/probe frames such as
640 ps and 648.6 ps were intentionally excluded from this staged collection.

Early raw insertion files that only exist as PDB are placed under
`pdb_only_reference/`.  The original files were copied only; no historical
workflow outputs were moved or overwritten.  The collection includes
`manifest.tsv` and `manifest.json` with source paths, stage descriptions, byte
counts, and SHA-256 checksums.


### 2026-08-19 - reading the original dry 2D membrane builder before line 1997

The first part of
`Algorithms_for_building_2D_membrane/make_dry_membrane.sh` was reviewed as the
reference for dry 2D membrane construction before crosslink insertion.  Up to
line 1997, the original workflow performs:

- defines and validates dry-builder/crosslink-selector environment variables;
- writes fixed monomer PDB templates such as `1S`, `1R`, `2R`, `3R`, and `3E`
  directly inside the shell script;
- uses `polyconf`/`polyconstruct` to build one polymer chain (`test0.pdb`) by
  joining fixed residue templates through fixed atom names `C2-C1`, while
  removing dummy atoms such as `Cx/Cy`;
- repeatedly shuffles/solves dihedrals until a valid single-chain conformation
  is obtained;
- creates an empty dry membrane box with fixed `Lx = Ly = 34.643224 nm` and
  `Lz` scaled by `atom_num * Num_of_Chain`;
- inserts `Num_of_Chain` copies of the single chain into the dry box with a
  minimum atom distance of 0.25 nm;
- verifies atom and residue counts immediately after insertion;
- copies the fixed `10Q5.ff`, `specbond.dat`, and `residuetypes.dat`;
- runs `gmx pdb2gmx` on the single-chain `test0.pdb`, then edits `topol.top`
  with fixed text substitutions so that the topology count matches
  `Num_of_Chain`;
- starts the first dry GROMACS energy minimization from the multi-chain
  `box.gro` using `pbc = xy`, wall potentials in `z`, and 3dc electrostatics.

For xpoly, the reusable design is the stage logic, not the hard-coded chemistry.
The xpoly version should replace fixed residue templates and fixed topology
text edits with data generated from the user-provided `--CRU`,
`--branching-residue`, caps, generated RTP/force-field/specbond package, and
the residue-state inventory.  The membrane builder should consume a generic
single-chain PDB plus generated force-field package, then produce the same
audited dry box insertion, count checks, `pdb2gmx`, first dry relaxation, and
later 2D-aware crosslink-selection inputs.


### 2026-08-19 - polyconf versus generic chain builder for xpoly dry membranes

The preferred near-term design is a hybrid approach: keep using `polyconf` as
the initial single-chain conformation backend, but make xpoly responsible for
generating the residue PDB templates, residue-state sequence, port atom names,
dummy/cap atoms, and force-field/topology package from the user's chemical
input.  This preserves the validated dry-membrane construction idea while
removing the hard-coded chemistry from the old shell workflow.

Reasons to keep `polyconf` initially:

- the old dry membrane workflow already depends on it successfully for
  generating physically plausible single-chain conformations;
- its dihedral shuffling/solver avoids many long-chain self-overlap problems
  that a new generic chain builder would have to solve from scratch;
- for current xpoly targets, the most urgent blocker is not the RTP/force-field
  layer but the membrane coordinate-building layer.

Reasons not to make `polyconf` the permanent only backend:

- it still requires explicit PDB residue templates and join atom mappings;
- xpoly must support arbitrary `--CRU`/CU/state inputs, so those templates and
  mappings must be generated rather than manually embedded;
- a future generic/RDKit-based builder may be useful for smoke tests,
  debugging, or systems where `polyconf` cannot handle the topology cleanly.

The resulting abstraction should be:

`chemical input -> xpoly residue-state templates -> single-chain builder backend -> single-chain PDB -> dry box insertion -> pdb2gmx/topology -> first dry relaxation`

The first backend can be `PolyconfChainBuilder`; a separate
`GenericChainBuilder` can remain a future backend or lightweight fallback, not
the immediate replacement for `polyconf`.

The embedded `insert_molecule_gro.py` was also rechecked.  It explicitly
enforces that each inserted polymer chain fits inside the z bounds of the box:
after random rotation, it chooses a z translation interval from the molecule's
rotated `zmin/zmax` so that the entire molecule lies between `0` and `box_z`.
Thus the insertion stage does not intentionally place chains across the top or
bottom membrane boundary.  Its overlap check still uses minimum-image distances
in all three directions, which is conservative for a z-walled membrane: it may
reject chains that are close across the z boundary even though z is not meant
to be periodic, but it should not create z-crossing chains.


### 2026-08-19 - dummy atoms required by polyconf residue templates

The xpoly-generated residue PDB templates for the `polyconf` backend must
contain temporary dummy/guide atoms at the polymerization ports.  These are not
GROMACS virtual sites and are not force-field atoms.  They exist only while
`polyconf` assembles and conformationally adjusts a chain, and must be omitted
from the final single-chain PDB before `pdb2gmx`.

The original builder demonstrates the required convention explicitly:

- an internal residue contains a left dummy (`Cy`) bonded to its left real
  backbone atom (`C1`) and a right dummy (`Cx`) bonded to its right real
  backbone atom (`C2`);
- the starting residue has its real starting cap and only the right dummy;
- the ending residue has only the left dummy and its real ending cap;
- `Polymer.extend()` is called with
  `P=C1, Q=Cx, R=Cy, S=C2` and joins the existing `C2` to the incoming `C1`;
- `polyconf` translates the incoming `C1` onto the existing `Cx`, then aligns
  the incoming `C1->Cy` direction with the existing `Cx->C2` direction;
- `shuffler()` and `dihedral_solver()` exclude `Cx/Cy` from clash tests, and
  `PDB.save(dummies='Cx Cy')` removes them from the final PDB.

For mapped CRU input such as `[*:1]...[*:2]`, xpoly should therefore interpret
the left and right wildcard atoms as construction ports and generate two
separate layers of data: the real attachment atoms that remain in the polymer,
and temporary dummy coordinates that define where the neighboring attachment
atoms should be placed.  Dummy coordinates must preserve a chemically sensible
bond direction and approximate bond length; merely adding arbitrary marker
atoms is insufficient.  Atom names in the final PDB must remain identical to
the generated RTP names, whereas dummy names must be reserved construction-only
names that never enter RTP, RESP, atom typing, topology, or final QC.

Terminology clarification: `right_real` is not a separate category from
`real atoms`.  All chemically present atoms are real atoms; `left_real` and
`right_real` are the two real attachment atoms within that set, identified as
the atoms directly neighboring the left and right mapped wildcard ports.  For
PE input `[*:1]CC[*:2]`, the first carbon is `left_real`, the second carbon is
`right_real`, and a starting template is conceptually
`H-C_left-C_right-Cx`.  After removal of `Cx`, `C_right` forms the real bond to
`C_left` of the next residue.  This corresponds directly to the original
templates, where `C1` is the left real attachment atom, `C2` is the right real
attachment atom, and `Cx` is the temporary right-side guide atom.


### 2026-08-19 - system181 CU PDB templates for the polyconf backend

The first concrete xpoly-to-PolyConf template set was generated for system181
without changing any historical workflow or RTP file.  The reliable 3D
geometry source is the original dry-membrane builder's mature-polymer templates:

- `1S5` for the capped CU0 chain start (`S00`);
- `1R5` for internal CU0 (`N00`);
- `2R` for internal CU1 through CU8 (`N01` through `N08`);
- `3R` for internal CU9 (`N09`);
- `3E` for capped CU9 chain end (`E09`).

The current system181 typing-model MOL2 coordinates were deliberately not used:
those coordinates are a grid-like atom-typing scaffold rather than a physical
monomer geometry.  The existing RTP atom types retain the original template
and zero-based atom index (for example, `2R_000`), which provides an auditable,
unambiguous mapping from the old physical coordinates to the current RTP atom
names.

Because `polyconf.Polymer.extend()` accepts one shared `P/Q/R/S` name mapping
for the existing and incoming residues, each construction PDB temporarily uses
`C1` and `C2` for the real left and right attachment atoms.  Other real atoms
already use their current RTP names.  `Cx` and `Cy` remain construction-only
right and left guide atoms.  After PolyConf saves a chain without `Cx/Cy`, a
residue-aware postprocessing step restores `C1/C2` to the appropriate RTP names
(for example, `S00: C01/C012`, `N01: C11/C17`, and `N09: C91/C98`).

Outputs are under
`xpoly_mainline_20260718/runs/system181_polyconf_templates_20260819/`.  Twelve
PDB templates were generated, together with JSON/CSV manifests and atom-name
provenance.  A two-CRU, 20-CU PolyConf probe exercised every template.  It
contained 342 final atoms, no dummy atoms, all expected RTP atom names, and 19
explicit inter-residue bonds with lengths from 1.528 to 1.530 Angstrom.  The
restored PDB passed `gmx pdb2gmx` with the current `10Q5_SYSTEM181` force field
and passed `gmx grompp` after placement in an explicit 12 nm probe box.

The PolyConstruct paper, official repository, and documentation were also
checked.  They explicitly require PolyConf monomer PDBs to include all atoms
present in the final polymer, adjacent-monomer dummy atoms, and CONECT records;
they also recommend mature-polymer, physically sensible monomer geometries.
This agrees with the template design used here.


### 2026-08-19 - Reusing one PolyConf template for equivalent VP CUs

The user proposed merging system181 construction templates `N01` through
`N08`, because CU1 through CU8 have the same vinylpyridine SMILES and RESP-cap
definition.  Inspection of the generated RTP confirms that these eight normal
CU residues are chemically equivalent: after normalizing their position-based
atom names, they have the same 15 atoms, atom types, RESP charges, internal
bonds, and mature-polymer geometry.  They all originate from the same `2R`
physical template.

The recommended design distinguishes chemical template identity from sequence
position identity:

- PolyConf should reuse one common VP construction template for CU1--CU8.
- The chain sequence/audit must still retain `cu_index=1..8` and the CRU-local
  position of every occurrence.
- Branching eligibility must continue to be evaluated from this sequence
  metadata (`--branching-index`), not inferred only from the PDB/RTP residue
  name.
- RESP and atom-typing calculations should also deduplicate these CUs by their
  chemical-state key (canonical CU graph, directional RESP caps, charge, and
  reaction state), while recording every CRU position represented by the key.

This does not conflict with xpoly conceptually.  It improves the intended
separation between chemistry and sequence.  It would, however, conflict with
the current generated system181 files if seven residue definitions were simply
deleted: the existing RTP atom names and cross-residue `+atom` references are
position-specific, and some current inventories map CU positions to `N01`--
`N08`.  The safe near-term change is therefore to deduplicate the PolyConf
geometry/template layer while preserving logical CU indices.  A later RTP
deduplication can introduce one common VP residue with generic atom names only
after chain construction, cross-residue bond references, branching selection,
and audit records no longer rely on residue-name identity for CU position.

The stronger target design is nevertheless feasible: CU indices 1--8 can use
one common PolyConf template and one common normal RTP residue.  Inspection also
shows that the corresponding post-reaction residues `B01`--`B08` are the same
chemical branch state after normalized atom renaming, so they can similarly be
represented by one `VP_BRANCH` RTP residue.  The current sixteen position-
specific specbond rows can then become two rules connecting the common branch
nitrogen to either XLINK endpoint.

For one RTP residue to work at every CRU position, all CU residue classes must
use a common naming contract for polymer ports, for example `PL` for the real
left attachment atom and `PR` for the real right attachment atom.  Each normal
residue can then express the inter-residue bond as `PR +PL`, independently of
the chemical identity of its right neighbor.  Without this universal port
naming, a single VP RTP cannot encode both an internal VP-to-VP connection and
the final VP-to-CU9 connection.  Sequence occurrences must remain separate
records such as `(chain_index, cru_index, cu_index, residue_instance_id,
chemical_template_id, reaction_state)`.  Thus RTP/template deduplication must
not deduplicate physical residue occurrences or erase `cu_index`; the latter is
still required for branching-index selection, sequence reconstruction, and
auditing.

The previously agreed CU-equivalence rule remains authoritative.  Two CU
states may share RESP/typing/template/RTP work only when their direction-aware
chemical-state keys match: canonical CU graph with mapped left/right ports,
canonical left RESP cap, canonical right RESP cap, CU target charge, and
reaction/terminal state.  Left and right caps are not an unordered set.  Thus
the same CU core with `[O[*],N[*]]` and `[N[*],O[*]]` remains non-equivalent
under the current rule, whereas repeated CU cores with the same one-cap form
such as `[N[*]]` (expanded to the same left and right cap) are equivalent.
Branch states additionally require the same branching graph, attachment port,
crosslinker/product state, and target-charge constraints.  Sequence positions
may differ without breaking chemical equivalence; their `cu_index` values are
retained as occurrence metadata rather than included merely to force distinct
chemical templates.


### 2026-08-19 - Generic state/equivalence-class template names

The temporary chemical label `VP` was removed from the PolyConf template names
because xpoly must support arbitrary polymer chemistry.  Construction-template
names now encode only residue state and chemical equivalence class:

- `S00`: starting state of equivalence class 00 (system181 CU0);
- `N00`: normal state of equivalence class 00;
- `N01`: one shared normal template for equivalent system181 CU1--CU8;
- `N02`: normal state of equivalence class 02 (system181 CU9);
- `E02`: ending state of equivalence class 02.

The numeric suffix is an equivalence-class identifier, not `cu_index`.  Every
physical occurrence still records its original `cu_index` in sequence/audit
metadata.  The generator and output directory were updated to contain only
these five templates.  A two-CRU PolyConf probe passed after the rename.  After
projection back to the current position-specific RTP snapshot, its final PDB
had exactly the same SHA-256 hash as before the rename, so the existing
successful `pdb2gmx`/`grompp` regression remains applicable.


### 2026-08-19 - Unified polymer ports and deduplicated system181 RTP

A non-overwriting deduplicated force-field package was generated under
`runs/system181_polyconf_templates_20260819/deduplicated_forcefield/`.  All
polymer CU residue classes now use `PL` and `PR` for the retained left and right
main-chain attachment atoms.  Consequently every non-terminal RTP residue can
express its forward polymer bond as `PR +PL`, independent of the chemical
identity of the following CU.

The chemically equivalent old normal residues `N01`--`N08` were proven
identical after generic atom renaming and merged into one `N01` RTP.  The
equivalent post-reaction residues `B01`--`B08` were likewise merged into one
`B01` RTP.  Original `N09/E09` became equivalence-class names `N02/E02`.
Together with `S00`, `N00`, and `XLK`, this reduced the active system181 RTP
set from 21 residue definitions to seven.  `cu_index` remains in the external
occurrence map and is not encoded in the deduplicated residue name.

The position-specific specbond table was reduced from 16 rows to two generic
rules: `B01:N2` to `XLK:CX1` and `B01:N2` to `XLK:CX16`.  The old crosslink
insertion audit was migrated to the new residue/atom names rather than discarded.

Validation passed at two levels.  A 20-CU PolyConf chain passed `pdb2gmx` and
`grompp` with exactly the old interaction counts and zero total charge.  The
10-chain, 150-CU-per-chain, 120-crosslinker raw structure was endpoint-reimaged
as in the established topology gate; GROMACS emitted 240 linking records and
the topology audit found 240/240 expected special bonds, zero missing bonds,
and zero extra endpoint bonds.  After applying the established H-O-C-O 1-4
pair filter, full-system `grompp` passed with no missing force-field parameters.
The old and new full topologies both contain 33970 bonds and total charge +240 e.
The charge warning is expected for this RTP-only regression because its input
does not include the required 240 chloride counterions; counterion insertion
remains a later membrane-system stage.


### 2026-08-19 - Boundary of the pre-crosslink dry-film stage

For discussion of `Algorithms_for_building_2D_membrane/make_dry_membrane.sh`
through line 2000, the workflow must be treated strictly as an uncrosslinked
dry-film stage.  It builds one uncrosslinked chain with PolyConf, inserts
multiple complete chains into an empty dry membrane box, validates atom and
residue inventories, generates the repeated-chain topology, and runs the first
energy minimization and dry annealing.  Crosslink candidate selection,
crosslinker insertion, crosslink-product charge, and the corresponding 240
chloride counterions have not occurred at this point.  Merely copying
`specbond.dat` does not create crosslinks.

The current `system181_polyconf_templates_20260819` work has generated generic
PolyConf residue templates and short/full topology regressions, but it has not
yet rerun the corrected 10-chain insertion stage.  Therefore there is not yet a
new formal multi-chain `box.gro` produced from the deduplicated
`S00/N00/N01/N02/E02` templates.  The existing
`runs/dry2d_integrated_20260815_1/system181/package/first_dry_relaxation/uncrosslinked_pdb2gmx.gro`
belongs to the earlier 2026-08-16 integrated attempt and must not be presented
as output of the corrected PolyConf-based dry-film build.


### 2026-08-19 - Corrected system181 PolyConf chain insertion

The corrected pre-crosslink dry-box stage was executed in a new, non-overwriting
directory: `runs/system181_uncrosslinked_polyconf_box_20260819/`. System181 has
10 CUs per CRU, so the requested 150 CUs per chain were built as 15 CRUs, not
150 CRUs. PolyConf generated one 150-CU chain from the generic
`S00/N00/N01/N02/E02` templates. Its 150 residue states and 149 junctions
passed validation, with no retained `Cx/Cy` guide atoms.

The original `insert_molecule_gro.py` embedded in
`Algorithms_for_building_2D_membrane/make_dry_membrane.sh` then inserted 10
rigid copies into the historical 34.643224 x 34.643224 x 12.0 nm dry box using
`min-dist=0.25 nm`, `max-trials=500000`, and seed 42. The resulting `box.gro`
contains 25,520 atoms and 1,500 residues. All ten chains have exactly 150 CUs
and 2,552 atoms, all coordinates are inside the box, and the minimum rounded
coordinate interchain distance under xy PBC with direct z is 0.319609 nm.
There are no `B01`, `XLK`, or chloride residues because this remains the
uncrosslinked pre-EM/pre-annealing stage.


### 2026-08-19 - `PL`/`PR` visualization artifact

The first corrected `box.gro` exposed a naming defect in the generic polymer
ports. Each of the 1,500 CU residues contains atom names `PL` and `PR`, giving
1,500 occurrences of each. Structure viewers that infer elements from GRO atom
names interpret their leading `P` as phosphorus, so the membrane appears to
contain 3,000 phosphorus atoms. These atoms are actually carbon: the source PDB
element columns are `C`, their RTP atom types map to GROMACS `CT` classes, and
their nonbonded masses are 12.011.

This is not a chemical or atom-typing error, but `PL`/`PR` are unsuitable
production atom names. Any correction must be synchronized across PolyConf
output, PDB/GRO files, RTP atoms and bonded references, residue migration
tables, and topology regressions. For system181, element-preserving names such
as `CPL` and `CPR` would avoid the visualization ambiguity. A future generic
scheme should preserve the real port element (`C*`, `N*`, `O*`, etc.) rather
than assigning every polymer port an element-free name beginning with `P`.


### 2026-08-19 - Element-preserving polymer port naming adopted

The production naming rule is now `<ELEMENT>P<L|R>`. Carbon ports are
`CPL/CPR`, nitrogen ports are `NPL/NPR`, and oxygen ports are `OPL/OPR`. A
shared `polymer_port_name()` implementation is used by both the PolyConf PDB
conversion and the system181 deduplicated RTP generator, so coordinate and
topology names cannot silently diverge. The helper enforces valid one- or
two-letter element symbols and the four-character PDB atom-name limit.

A non-overwriting regeneration was completed under
`runs/system181_element_ports_20260819/`. The corrected 10-chain box contains
1,500 `CPL` atoms and 1,500 `CPR` atoms, no `PL/PR` atoms, and no atom names
starting with `P`. Its 25,520 coordinates are exactly identical to the earlier
box, confirming that this change is naming-only. The regenerated full
10-chain/150-CU/120-crosslinker force-field regression found all 240 special
bonds and passed `grompp`; atoms, bonds, pairs, angles, and dihedrals match the
old validated topology counts. The complete mainline test suite passed 19/19.


### 2026-08-19 - Postmortem of the earlier uncrosslinked dry-box build

The earlier integrated attempt often had the correct chain/CU/atom inventory,
but its geometry did not come from a validated PolyConf-built full chain. It
used coordinates from CRU-neighborhood atom-typing graphs, tiled those local
models with a fixed 18 A motif translation, and added residue-dependent
coordinate jitter. Hydrogen coordinates received an additional perturbation
of up to 0.75 A, followed by a close-contact displacement pass. These
operations were useful as synthetic debugging seeds but were not a chemically
defensible replacement for constructing all 149 inter-CU junctions of a
150-CU chain.

The old placement path then treated those synthetic chains as rigid bodies and
only rotated them about z, whereas the historical `insert_molecule_gro.py`
performs a full random three-dimensional rotation, requires the complete chain
to fit within the direct z boundaries, and checks each insertion against all
previous chains. The old acceptance gate primarily checked atom/residue counts
and coordinates inside the box; it did not require a full-chain junction audit,
bond/angle geometry validation, or visual-stage review. Consequently a
numerically accepted seed could still be chemically poor.

The first relaxation was also reduced to a five-ps debug anneal at
300->600->300 K instead of faithfully using the established dry-builder
annealing protocol. Later cleanup, soft-potential, and formal-annealing work was
allowed to proceed before the chain-construction defect was resolved. Cleanup
is appropriate for post-crosslink overlap and piercing repair, but it should
not be expected to reconstruct an invalid uncrosslinked chain seed.

Additional process errors were mixing stage boundaries (temporarily discussing
crosslinker charge and 240 chloride ions before the line-2000 uncrosslinked
stage), running topology generation on the packed multi-chain object rather
than first validating one chain and repeating its molecule count, and adopting
the ambiguous `PL/PR` atom names. The latter was only a visualization naming
error, but it made 3,000 carbon atoms appear to be phosphorus. The corrected
workflow now separates these gates: PolyConf full-chain construction and
junction audit, whole-chain insertion, pre-crosslink inventory/geometry audit,
single-chain topology validation, first dry relaxation, and only then
crosslinking and counterion insertion.


### 2026-08-19 - System181 first dry relaxation and post-annealing audit

The corrected element-preserving system181 box was relaxed in the new
non-overwriting directory
`runs/system181_element_ports_20260819/first_dry_relaxation_11ns/`. Before
`grompp`, a strict topology-coordinate gate found that every residue had the
correct RTP atom-name inventory, but all 1,500 residues used a different
within-residue atom order from the order emitted by `pdb2gmx`. The coordinates
were therefore reordered by atom name to the single-chain `pdb2gmx` order.
All 25,520 atoms and 1,500 residues matched after reordering. Future PolyConf
PDB templates should be emitted in RTP `[ atoms ]` order, but this runtime
inventory and reorder gate must remain as a defensive check.

The first steepest-descent minimization used GPU short-range nonbonded work,
CPU PME, one thread-MPI rank, and 12 OpenMP threads. It converged in 1,750
steps to `Fmax = 497.44824 kJ mol^-1 nm^-1`. The established 11 ns dry-film
annealing schedule then completed all 11,000,000 steps in one attempt. PP,
PME, bonded interactions, coordinate updates, and constraints ran on GPU 0;
the measured performance was 196.615 ns/day and wall time was 1 h 20 min
33 s. No LINCS warning, NaN, CUDA error, or fatal GROMACS error was found.

Semiisotropic pressure coupling compressed x/y from 34.64322 nm to 4.98667 nm
while z remained 12.0 nm. This large change is expected because the input was
an intentionally sparse insertion box: the final full-box mass density is
1.00227 g/cm3. The result must still be interpreted as the relaxed
*uncrosslinked* source film: it contains 10 chains of 150 CUs, no crosslinkers,
and no chloride ions.

For complete QC, a separate flat topology was generated by expanding the
single-chain topology ten times. This file is explicitly geometry-QC-only and
is not used by GROMACS. Across all chains, 27,010 bonds and 48,000 angles were
checked against native force-field equilibrium values with no missing
parameters, warnings, or failures. The maximum bond displacement was
0.14734 A and the maximum angle displacement was 22.655 degrees. A 32-process
all-bond check, including C-H bonds, tested 1,500 automatically identified
aromatic rings and found zero piercings. There were zero z-crossing bonds and
zero ring-planarity failures. The 696 direct-coordinate long bonds are normal
xy periodic-image display bonds and have valid MIC geometry. Three apparent
out-of-box atoms at 4.987 nm were only GRO three-decimal rounding against a
4.98667 nm box; using a 0.00051 nm GRO-precision tolerance gives zero
out-of-box atoms.

The consolidated evidence is stored in `post_annealing_audit.json`. This
structure is accepted as the source for balanced 2D crosslink candidate
selection, not as the final crosslinked membrane.


### 2026-08-19 - What improved in the corrected dense uncrosslinked-film workflow

The corrected workflow improves the earlier integrated dry-film attempt at the
level of construction logic, not merely simulation duration. It now starts
from xpoly-generated, RTP-consistent CU templates and uses PolyConf to build a
chemically connected full chain. System181 is interpreted correctly as 15
ten-CU CRUs per chain, giving 150 CUs and 149 audited inter-CU junctions. The
earlier path tiled local atom-typing neighborhoods and perturbed their
coordinates, which could satisfy inventory checks without representing a
valid polymer chain.

Equivalent CU states are reused as one generic residue/template where their
CU SMILES, directional RESP caps, charge, and state are equivalent. Polymer
ports now preserve their element (`CPL/CPR`, `NPL/NPR`, `OPL/OPR`) instead of
using ambiguous `PL/PR` names. PolyConf guide atoms are removed before MD, and
the completed chain is checked for residue sequence, junction count, atom
inventory, and absence of retained guide atoms.

Whole chains are inserted as rigid molecules with full three-dimensional
random rotations. Every inserted chain must remain inside the direct z walls
and satisfy the interchain minimum-distance test under xy periodicity. This
replaces the earlier z-only rotations, motif translations, hydrogen jitter,
and post-hoc displacement of synthetic chains. The packed structure remains
uncrosslinked at this stage: crosslinkers and counterions are deliberately
deferred until after first dry relaxation.

Topology generation now validates one chain with `pdb2gmx`, repeats that
molecule in `[ molecules ]`, and explicitly verifies every packed residue
against the RTP atom-name inventory. Coordinates are reordered to the
`pdb2gmx`/RTP atom order when necessary. Future template generation should
emit RTP order directly, while retaining this runtime check as a hard gate.

The five-ps debug relaxation has been replaced by the established dry-film
protocol: converged steepest-descent EM followed by the complete 11 ns,
two-cycle 300/1500 K schedule with semiisotropic xy compression, fixed z,
xy PBC, and z walls. The sparse 34.64322 nm square insertion box compressed to
4.98667 nm square and reached a full-box dry density of 1.00227 g/cm3. GPU
execution makes the formal schedule practical rather than substituting a
short validation trajectory.

Finally, acceptance is evidence-based. A QC-only expanded topology ensures
that checks cover all ten repeated molecules, rather than silently checking
only the first chain. The gate includes all force-field-aware bonds and
angles, all-bond ring piercing including C-H, aromatic planarity, direct-z
crossing, xy-MIC interpretation, box bounds at GRO precision, trajectory
integrity, GROMACS warnings, and auditable JSON/CSV outputs. The resulting
structure is therefore a defensible dense uncrosslinked source membrane for
balanced crosslink selection, not merely a file that happened to finish MD.


### 2026-08-19 - Canonical residue atom order before PolyConf packing

The current mismatch is an ordering mismatch, not an atom-name inventory
mismatch. For example, the system181 `S00.pdb` template and the completed
PolyConf chain begin `CPL,H0I,H0J,CPR,...`, while the generated RTP `[ atoms ]`
order begins `CPL,C0E,C0C,C0A,...` and places `CPR` later. PolyConf preserved
the template-derived order; it did not randomly scramble the residue.

Therefore xpoly can avoid reordering an already packed `box.gro`. A single
canonical residue atom schema should be the source for both the RTP `[ atoms ]`
records and the PolyConf PDB template. PolyConf-only guide atoms such as `Cx`
remain outside this canonical MD atom inventory and are appended only where
PolyConf needs them. After PolyConf builds the complete single-chain PDB, xpoly
should canonicalize or validate every residue against the RTP order before the
chain is passed to `insert_molecule_gro.py`. Because the insertion script
copies complete molecules without changing atom order, the resulting box then
inherits the topology order directly.

The production gate should require unique atom names within each residue,
exact atom-name inventory equality, and exact atom-order equality between the
canonical chain PDB and RTP. A box-level check should remain, but normally act
as an assertion rather than a repair. If it fails, the preferred behavior is
to stop before `grompp` and report the offending residue; automatic box
reordering can remain only as an audited compatibility fallback for historical
inputs.


### 2026-08-19 - Cross-residue bonds are present, but deduplicated impropers are missing

The system181 active RTP uses production port names rather than the PolyConf
template guide names: the main-chain continuation is written once as
`CPR +CPL` in every nonterminal residue. A redundant reverse declaration such
as `-CPR CPL` is not required. `S00`, `N00`, `B01`, `N01`, and `N02` contain
the forward connection; terminal `E02` correctly does not. The completed TPR
contains exactly 1,490 cross-residue bonds for ten 150-CU chains, together
with 8,940 cross-residue angles and 20,870 cross-residue proper dihedrals.

However, the active deduplicated `aminoacids.rtp` contains no `[ impropers ]`
sections. The generated single-chain topology has 7,476 function-3 RB proper
dihedrals and no improper interaction; the ten-chain TPR likewise reports zero
impropers. This is an xpoly improper-generation defect. Historical residue
files such as `1S5.rtp`, `1R5.rtp`, `2R.rtp`, `3R.rtp`, and `3E.rtp` happen to
contain aromatic-planarity impropers and expose the omission for system181,
but they are regression oracles only. They cannot be the production source of
new assignments because future polymers will not have such parent RTP files.

The successful ring-planarity geometry QC after annealing does not prove that
the intended force-field terms were assigned; proper ring torsions can keep a
particular trajectory nearly planar. Before this force-field package is called
complete, xpoly must infer and emit impropers from the assembled chemical graph
and the selected force-field assignment rules, including quartets that cross a
residue boundary through `+` or `-` ports. It must then run `pdb2gmx` and audit
expected versus written improper quartets and parameter provenance. Missing
native assignments must be a hard failure rather than a geometry-only warning.


### 2026-08-20 - Immediate mainline modification priorities

The next mainline work should be kept to four ordered priorities.

1. Establish one canonical residue atom schema. Emit RTP `[ atoms ]` and
   PolyConf PDB templates from the same ordered records, keep PolyConf-only
   guide atoms separate, and require the completed single-chain PDB to match
   RTP atom names and order before packing. `box.gro` reordering should become
   a historical compatibility fallback, not the normal workflow.
2. Generate the complete bonded residue definition, not only atoms and bonds.
   Xpoly must infer proper/improper assignments from each assembled ordinary or
   crosslinked chemical graph using force-field-specific rules, then project
   quartets into residue templates with `+/-` neighboring-residue references.
   Historical RTP quartets are regression references, not generation inputs.
   Native GROMACS parameter provenance must be retained; missing assignments
   are hard failures and must not be hidden by overlays or geometry QC.
3. Add expected-versus-written topology audits after `pdb2gmx`: chain junction
   bonds, cross-residue angles/proper dihedrals, internal and cross-residue
   impropers, special bonds when applicable, and parameter completeness. A
   structure looking planar is not evidence that an improper was assigned.
4. Regenerate the system181 force-field package and topology, then rerun the
   first dry EM and full 11 ns annealing. Repeat the all-chain bond, angle,
   improper, ring-planarity, piercing, box, density, and GROMACS-log audits
   before accepting the structure for crosslink candidate selection.

The existing `CPR +CPL` continuation rule is already correct and should not be
changed merely to add a redundant reverse bond declaration.


### 2026-08-20 - Xpoly-owned improper generation

Improper assignment has two separate responsibilities. Xpoly owns quartet
generation: it assembles a sufficiently complete ordinary or crosslinked
chemical graph, identifies planar centers and their three bonded neighbors,
chooses a deterministic GROMACS-compatible atom ordering, and projects atoms
outside the current residue as `+` or `-` port references. This must cover
aromatic and heteroaromatic ring atoms, carbonyl and other trigonal carbons,
planar amide-like nitrogens, exocyclic hydrogens/substituents that must remain
in a ring plane, and corresponding cross-residue cases. Xpoly must not add
chirality impropers where the selected force field does not use them.

The force-field adapter owns applicability and parameter lookup. For OPLS-AA,
xpoly should map Foyer atom types to exact GROMACS atom-type rows and bonded
classes, then apply explicit improper assignment patterns associated with
native GROMACS parameter families or macros such as aromatic-carbon,
sp2-carbon, carbonyl, and planar-nitrogen impropers. The force constant and
functional form come from the selected force field, not from an arbitrary
xpoly default and not from a historical residue file. The correct audit label
is `generated_improper_assignment / native_gromacs_parameter`.

If a chemical graph requires an improper but the selected force field has no
matching native parameter, packaging must stop with a missing-parameter report.
An explicit user overlay may be supported later, but must remain visible as a
production caveat. Historical system181 RTP files can be used to compare
coverage and catch regressions; disagreement must be audited and reviewed, not
silently resolved by copying the historical quartet.


### 2026-08-20 - Improper support existed; system181 used an incomplete side path

Review of the code and validated artifacts confirms that xpoly did not need a
new improper engine from scratch. The generalized `copolymer_forcefield.py`
already builds ordinary residue continuation bonds, detects internal aromatic
and carbonyl planarity centers from assembled graphs, and emits RTP
`[ impropers ]` entries with native GROMACS macros. The COP3 production RTP
contains aromatic and carbonyl assignments, and its generated topology contains
3,800 function-1 impropers in addition to 47,010 function-3 proper dihedrals.
The PS-DVB force-field path likewise generated six aromatic impropers per
crosslinker residue.

Cross-special-bond impropers were also implemented. The force-field stage
writes audited templates; after `pdb2gmx` provides final atom IDs,
`copolymer_topology.py` appends the required topology terms. Existing accepted
audits include 120 PHEMA-EGDMA ester-carbonyl impropers, 120 PAM-MBAA
amide-carbonyl impropers, and 500 PMMA-TEGDMA ester-carbonyl impropers.

System181 followed a different CU-state path. `cu_state_forcefield.py` created
an improper candidate plan but explicitly left "generate and audit
aromatic/ring impropers" in `missing_tasks_before_pdb2gmx`. The later
system181 package and equivalence-deduplication scripts were nevertheless used
to construct the active RTP. The deduplication script can preserve an
`impropers` subsection if one exists, but the upstream CU-state RTP contained
none, so there was nothing to preserve. This is an integration-gate regression:
an explicitly incomplete draft path was allowed to reach `pdb2gmx` and the dry
annealing stage.

The repair should therefore consolidate system181 onto the existing generalized
graph-based assignment engine, extend that engine where the large CU/state
representation requires it, and enforce `missing_tasks_before_pdb2gmx == []`
as a hard packaging gate. It should not copy historical system181 RTP
quartets, and it should not create a second independent improper generator.


### 2026-08-20 - Revised implementation priorities after locating the regression

The immediate work is now narrower than building a new improper subsystem.
First, system181 CU/state graphs must be adapted to the existing generalized
`copolymer_forcefield` assignment engine, so ordinary continuation bonds,
internal graph-derived impropers, and cross-special-bond improper templates all
come from one implementation. Second, interaction generation must precede
residue equivalence deduplication. Equivalence signatures must include ordered
atoms, types, charges, bonds, port behavior, proper/improper assignments, and
cross-residue references; residues may be merged only when the complete
force-field definitions agree.

Third, one canonical ordered residue schema must emit both RTP and PolyConf PDB
templates. The completed chain must match RTP atom inventory and order before
packing. Fourth, draft status must become a hard gate:
`missing_tasks_before_pdb2gmx` must be empty, every graph-required improper
must have a native parameter, and `pdb2gmx` output must match expected
connections and improper quartets. Finally, system181 must be regenerated and
the EM/11 ns dry relaxation repeated; the existing annealed structure is useful
as a geometry reference but not as the final force-field-validated source.


### 2026-08-20 - Implemented CU-state improper and canonical-order repair

The repair was implemented in a new regression run at
`runs/system181_improper_pipeline_20260820/`; historical validated force-field
and annealing outputs were not used as sources of improper quartets. The new
`improper_assignments.py` module infers aromatic/heteroaromatic and carbonyl
planarity centers from retained molecular graphs. It writes RTP-local
assignments directly, resolves ordinary inter-CU neighbors as `+atom` or
`-atom`, and retains a one-atom special-bond boundary as an explicit topology
augmentation template. The generalized `copolymer_forcefield.py` path and the
CU-state path now use this shared inference logic.

For system181, graph regeneration produced 104 RTP-local improper assignments,
8 pre-deduplication branch-to-linker improper templates, and zero unresolved
assignments. Each CU1-CU8 branch state has five internal aromatic-carbon
impropers and one external aromatic-nitrogen template. Each ordinary VP state
has five internal aromatic-carbon impropers. CU0 and CU9 states each have six
internal ring impropers. The eight chemically equivalent branch templates
collapse to one B01 template after force-field equivalence deduplication.

The CU-state readiness gate was corrected. `production_ready` can no longer be
true while `missing_tasks_before_pdb2gmx` is nonempty. The RTP stage now exposes
`rtp_ready_for_pdb2gmx`; force-field packaging refuses an incomplete RTP and
removes stale `*.ff` products in its own generated-output directory. The
deduplication stage also refuses a zero-improper source, verifies that the
selected source and output improper counts are identical, includes all RTP
sections in the normal/branch equivalence signatures, and preserves an audited
cross-special-bond template file.

PolyConf construction templates now order all real atoms according to the RTP
`[ atoms ]` order and append only the temporary guide atoms afterward. All
equivalent RTP states sharing one template must also share the same source-index
order. The completed PolyConf PDB is checked residue by residue for both exact
atom inventory and exact order. A 20-CU probe and a production-size 150-CU
single chain both passed this gate. The repeated-chain topology helper now
leaves an already canonical `box.gro` byte-for-byte unchanged; coordinate
reordering is retained only as an explicitly audited compatibility path for old
inputs.

The topology gate now materializes graph-derived cross-special-bond impropers
after `pdb2gmx`, then performs an exact expected-versus-written quartet audit
before `grompp`. Results in the new regression run are:

- 20-CU unlinked probe: expected 104, written 104, missing 0, unexpected 0;
- 150-CU unlinked chain: expected 780, written 780, missing 0, unexpected 0;
- full 10-chain/150-CU/120-crosslink system181 topology: expected 8,040,
  written 8,040, including exactly 240 cross-special-bond impropers; missing 0,
  unexpected 0, unresolved 0;
- full topology: 240/240 special bonds found, `pdb2gmx` passed, `grompp`
  passed, missing force-field parameters 0, and raw topology charge +240 e as
  expected before adding 240 chloride counterions.

The package-copy path was also hardened: an audit containing historical
absolute raw-artifact paths is rebased to matching files under the active
package, and the topology gate rejects paths outside that package. This avoids
accidentally modifying a historical run when a package is cloned for
regression. The existing shared improper logic was additionally checked against
PHEMA-EGDMA, PAM-MBAA, and COP3 packages; their internal/cross-special
assignment counts remained consistent with the earlier validated behavior.

The corrected force-field/topology construction is now validated, but a new
force-field-valid 10-chain dry box EM and formal 11 ns annealing run has not yet
been launched. The earlier annealed coordinates remain a geometry reference;
they are not reclassified as the final corrected-force-field result.

### 2026-08-20 - Clarification: shared improper refactor, not a new capability

The earlier description "new graph-driven improper generation module" was
misleading. Xpoly's established `copolymer_forcefield.py` path already generated
residue-local aromatic/carbonyl impropers and cross-residue assignments, while
`copolymer_topology.py` already materialized special-bond boundary impropers
after `pdb2gmx`. The system181 problem was specific to the separate
`cu_state_forcefield.py` path: it emitted an improper plan but did not turn all
graph-required centers into concrete RTP or post-`pdb2gmx` quartets.

`improper_assignments.py` therefore extracts and generalizes the existing
embedded inference logic as one shared implementation. Both the established
copolymer path and the CU-state path now call it. It handles RTP-local
assignments, ordinary sequential residue boundaries through `+atom`/`-atom`,
and specbond-created boundaries through audited topology augmentation. This is
a refactor plus completion of the CU-state integration, not evidence that the
older xpoly workflow lacked improper support.

### 2026-08-20 - Crosslinked dry-membrane stage after line 2000

The post-line-2000 section of `Algorithms_for_building_2D_membrane/
make_dry_membrane.sh` uses the first annealed uncrosslinked dry membrane as a
common source by default. It wraps atoms, stores `common_uncrosslinked.gro` and
its topology, evaluates the source membrane, and then generates several
independent crosslinked candidates (five by default).

For each candidate, the script removes solvent from the common source, writes a
chemistry-specific `2C` fragment, and generates many raw balanced crosslink
selections (twelve by default). Raw trials vary random seed and minimum
endpoint distance and are run in parallel. Selection is restricted to
different chains and uses exact per-chain endpoint quotas, sequence separation,
chain-pair diversity, local-z compatibility, and xy/z spatial balance. Raw
trials are scored first; the best are replayed through the full insertion and
topology path until `pdb2gmx`/`specbond` reports `missing=0`.

The chemistry-specific insertion replaces two selected `2R` residues by one
prebuilt crosslink fragment, renames the four neighboring boundary residues to
`2CU`/`2CD`, positions the fragment endpoints near their target atoms, adds the
four special-bond connections, and inserts two chloride ions per crosslinker.
The result is reimaged for direct-space `pdb2gmx` matching and audited against
the expected special bonds. A pre-relaxation membrane QC is then recorded.

The accepted raw structure and GROMACS topology are converted to LAMMPS by
InterMol. After box/bonded-image checks, LAMMPS applies soft nonbonded
interactions, a conjugate-gradient minimization, 200 ps of 1000 K xy-coupled
NPT with z walls/fixed z extent, and a final minimization. ASE converts the
result back to GRO and the membrane is centered along z. GROMACS then performs
steepest-descent EM followed by an 11 ns, two-high-temperature-cycle annealing
schedule (300/1500 K) with xy periodicity and z walls.

Each annealed candidate is evaluated for polymer and crosslink xy/z
uniformity, membrane thickness, in-plane anisotropy, chain endpoint balance,
chain-pair coverage and partner diversity. Finalization requires at least three
hard-gate candidates by default, forms a Pareto set, selects a compromise
candidate, and atomically publishes its structure, topology, force field,
selection reports, QC tables, and `dry_stage_complete.json` under
`make_membrane_crosslinked/`.

For xpoly integration, the workflow logic is reusable but the chemistry layer
is not yet generic. Hard-coded `2R`, `2CU`, `2CD`, `2C*`, `10Q5.ff`, atom names,
crosslink-length templates, crosslink-count formula, and the assumption of two
chlorides per crosslink must be replaced by package metadata generated from
the xpoly CU/state, charge, RTP, specbond, and crosslink-product definitions.

### 2026-08-20 - Proposed integration of the dry 2D builder into xpoly

The old shell script should be treated as a validated behavioral reference,
not copied into the mainline as one large subprocess. Xpoly should separate the
chemistry package from a chemistry-independent membrane engine. The chemistry
package must expose canonical residue/atom schemas, PolyConf templates,
ordinary and branch-eligible residue states, reaction mode, product-state and
leaving-atom transformations, crosslink fragment attachment ports, specbond
rules, charge delta/counterion policy, force-field provenance, and all RTP
proper/improper definitions. The membrane engine should consume only this
contract and must never search for literal names such as `2R`, `2CU`, `2CD`, or
`2C`.

The proposed physical state machine is: package readiness; canonical single
chain construction with PolyConf; guide-atom removal and exact PDB/RTP
inventory/order audit; multi-chain insertion into an xy-periodic, z-bounded dry
box; unlinked topology generation; first dry EM/annealing; frozen common source
publication; parallel raw balanced crosslink selection from the actual relaxed
coordinates; generic reaction application; exact pdb2gmx/specbond/improper and
parameter gates; xpoly geometry cleanup; GROMACS EM and formal 11 ns annealing;
post-annealing membrane QC; hard-gate/Pareto candidate selection and atomic
publication of the selected package.

The original first dry relaxation, balanced-selector objectives, formal
annealing schedule, membrane metrics, hard gates, and Pareto finalizer are
reusable. Xpoly's existing generated RTP/force-field package, canonical
PolyConf templates, topology audits, and current piercing/bond cleanup loop
should replace the old fixed chemistry and long LAMMPS soft-NPT section. A
long-soft-NPT backend may remain optional for regression, but it should not be
the default cleanup engine.

Reaction application must support at least two metadata-driven modes:
prebuilt-fragment replacement and leaving-atom removal followed by direct
specbond connection. Counterions must be derived from the audited reaction
charge change and ion valence, then validated against the final topology
charge; they must not be assumed to be two chlorides per crosslink. Likewise,
chain count, total CUs per chain, CRUs per chain, crosslink count, candidate
count, xy/z selection policy, and compute resources must be explicit run
configuration rather than chemistry-specific formulas.

Each stage should write immutable coordinates/topology plus JSON/CSV evidence
and a completion marker. Resume should be based on input hashes and passed
gates, not merely file existence. CPU-only raw selectors can run in parallel,
whereas GPU GROMACS stages need an explicit resource scheduler. The current
`dry2d_integrated.py` can provide working functions, but its system-specific
entry points and coordinate builder should be progressively replaced by this
generic package contract instead of becoming the permanent architecture.

### 2026-08-20 - Immediate next stage: generic balanced selector

The next implementation stage should stop after selecting and auditing
crosslink endpoint pairs. It must not yet insert the linker, change residue
states, run `pdb2gmx`, or relax the crosslinked structure. For the first
system181 application, the coordinate source should be the inspected 11 ns
uncrosslinked membrane at `runs/system181_element_ports_20260819/
first_dry_relaxation_11ns/annealing.gro`, not an older dry2d-integrated raw or
short-relaxation artifact.

The selector input contract should contain: the immutable relaxed GRO and its
hash; a residue-instance inventory mapping each global residue ordinal to chain,
CRU, CU, source state and source residue name; a reaction-site schema mapping
each eligible precursor state/atom to its post-reaction branch state/atom; and
a run configuration containing target crosslinks, xy-only PBC, distance window,
minimum sequence spacing, candidate count/seeds and balance controls. GRO alone
is insufficient because it does not robustly preserve the semantic chain/CU
identity required by a generic copolymer selector.

Production selection must use actual reactive-atom coordinates. The current
system181 fallback to deterministic proxy coordinates is acceptable only for a
planning audit and must be a hard error in production mode. Pair distances use
minimum image displacement in x and y and direct displacement in z. The
linker-feasible distance interval must be reaction metadata or an explicit run
override; it must not be a literal system181 constant hidden in the algorithm.

Candidate generation requires different chains, distinct endpoint instances,
eligible source states, and feasible distance. Selection then balances exact or
floor/ceiling per-chain endpoint quotas, chain-pair coverage and partner degree,
pair reuse, selected-site sequence spacing, CU-position/site-class use, xy/z
spatial bins, local z compatibility and crosslink-center clustering. The
existing validated balanced-selection logic should be extracted and adapted,
not rewritten from scratch. Fixed reference gates such as pair coverage 40,
partner degree 7 and pair maximum 5 should be derived from chain and crosslink
counts, while preserving those exact values for the 10-chain/120-link reference
case.

Each raw trial should emit endpoint and pair tables plus metrics without
changing coordinates. Multiple seeds are CPU-parallel. The accepted selector
package must prove: exactly 120 pairs and 240 unique endpoints for system181;
no intrachain pair, duplicate endpoint or z-PBC pairing; every site is eligible;
all distances satisfy the configured interval; per-chain endpoint imbalance is
zero for the divisible 240/10 case; sequence-spacing and pair-diversity gates
pass; and rerunning with the same input hashes, configuration and seed produces
identical output. Only this selected/audited output should be consumed by the
subsequent generic reaction-application stage.

### 2026-08-20 - Selector source structure fixed

The user confirmed that the generic-selector work must start from
`runs/system181_element_ports_20260819/first_dry_relaxation_11ns/annealing.gro`.
This file is the immutable and exclusive coordinate source for the first
system181 selector validation. Its SHA-256 is
`861553af0854467a1806ff9ef80529879c942e886e954aff912fed75ad24455f`.
It contains 25,520 atoms and 1,500 residue blocks, consistent with 10 chains of
150 CUs, in a 4.98667 x 4.98667 x 12.00000 nm box. The accompanying first-dry
completion audit reports `accepted=true`. Older dry2d-integrated coordinates
must not be substituted for this source.

### 2026-08-20 - Confirmed understanding of selector and post-insertion path

The runtime implementation was checked rather than relying only on the large
shell heredoc. `make_dry_membrane.sh` overwrites its generated helper with
`Algorithms_for_building_2D_membrane/xlink_full_pipeline_v5.py`; this v5 file is
therefore the selection/insertion reference that must be extracted.

Its selector first identifies eligible `2R:N2` sites whose two neighboring
residues are also `2R`, creates only inter-chain candidate edges in a configured
distance window, and applies MIC in the explicitly selected dimensions. The
production `chain_driven` path enforces endpoint uniqueness, minimum selected
site separation along each chain, floor/ceiling exact per-chain endpoint
quotas, and then scores or gates sequence bins, xy crosslink-center bins,
membrane-relative z center/endpoint bins, chain-pair reuse and coverage,
partner degree, center clustering and distance. Multiple randomized quota
trials are compared, and the shell additionally runs multiple raw seeds in
parallel before replaying the best trials through full construction.

The old insertion chemistry removes the two selected `2R` center residues,
renames their four neighbors to `2CU`/`2CD`, renames the boundary atoms, aligns
the prebuilt `2C5` fragment by its `N3-N4` axis to the selected `N2-N2` vector,
places `C01-C04` near the four boundary targets, preserves/rebuilds CONECT
records, inserts two chlorides per linker, reimages special-bond endpoints for
direct-space `pdb2gmx`, runs `pdb2gmx -merge all`, and requires an exact
`missing=0` special-bond audit.

After insertion, the shell records pre-relaxation membrane QC, converts the
GROMACS topology/coordinates with InterMol, repairs LAMMPS z bounds and audits
direct/MIC bonded geometry, runs soft CG minimization + 200 ps 1000 K xy-NPT +
CG minimization, converts back with ASE, centers z, runs GROMACS steepest
descent, performs the formal 11 ns annealing, evaluates dry-membrane geometry
and crosslink distribution, and applies hard gates plus Pareto finalization.

For current xpoly system181, this old insertion operation must not be copied
literally. The generated package maps ordinary VP `N01` to branch state `B01`
without changing its atom inventory, and defines two special bonds per linker:
`B01:N2-XLK:CX1` and `B01:N2-XLK:CX16`. Thus the generic selector can preserve
the validated balancing behavior, but the next reaction stage must perform an
`N01 -> B01` state transition, insert a separate `XLK`, add charge-derived
counterions, and build/audit those two graph-defined bonds. Understanding of the
reference behavior is complete; validation of the generalized implementation
still requires a real run on the fixed 11 ns source and must not be claimed in
advance.

### 2026-08-20 - Newly uploaded make_dry_membrane.sh versus prior version

The replaced script was compared with the preserved prior version
`Algorithms_for_building_2D_membrane/make_dry_membrane_0.sh`. The prior file has
7,361 lines; the new file has 10,683 lines. Of the 3,336 inserted lines, about
3,270 form a self-contained helper bootstrap. It embeds base64 copies of
`xlink_full_pipeline_v5.py`, `dry_membrane_qc_v5.py`, and
`finalize_dry_candidates_v5.py`, materializes them in a private runtime
directory, and normally deletes that directory on exit. Decoded hashes exactly
match the three external v5 helper files. Consequently, balanced selection,
fixed `2R/2CU/2CD/2C5` insertion chemistry, candidate QC, hard gates and Pareto
selection are behaviorally unchanged; the new script prevents helper-version
drift rather than introducing a new selector.

The remaining changes concern runtime isolation and resource control. The new
script no longer initializes conda or automatically activates the
`polyconstruct` environment; PolyConf must already import in the active Python
runtime. GROMACS calls now use `REQUESTED_PHYSICAL_CORES` instead of a literal
12 OpenMP threads. LAMMPS now requires explicit absolute paths/environment
metadata (`LAMMPS_MPIRUN`, `LMP_MPI`, `LAMMPS_ENV`,
`LAMMPS_LD_LIBRARY_PATH`, ranks and OMP threads), unsets Python path variables,
sets the intended conda-library path, restricts BLAS helper threads, and invokes
MPI with `slot:OVERSUBSCRIBE`. These changes make MPI/conda behavior more
deterministic but add launcher prerequisites.

No changes were found in the LAMMPS soft potential, CG/1000 K 200 ps xy-NPT/CG
sequence, post-LAMMPS ASE and z-centering path, GROMACS EM, 11 ns temperature
schedule, or final membrane metrics. A compatibility issue remains in the
uploaded script set: `make_dry_membrane.sh` now requires `LAMMPS_MPIRUN`,
`LAMMPS_ENV`, and `LAMMPS_LD_LIBRARY_PATH`, while the adjacent current
`pipe_line.sh` visibly exports `LMP_MPI` but does not define those three values.
Unless they are supplied by an external scheduler/wrapper, the new script will
fail its startup validation. `REQUESTED_PHYSICAL_CORES` is also supplied by
`pipe_line.sh`, not defaulted in `make_dry_membrane.sh` itself.

### 2026-08-20 - xlink_full_pipeline_v5.py as selector reference

The generic xpoly selector should use `xlink_full_pipeline_v5.py` as its primary
behavioral reference, but only the site-pair generation, chain-driven balancing
and selection-report portions belong in the selector. Fixed chemistry routines
such as `find_2R_N2_atoms`, neighboring `2R` checks, `2CU/2CD` renaming, `2C5`
alignment/insertion, chloride insertion and `pdb2gmx` execution must remain
outside this module.

The proposed generic API consumes an immutable GRO, a residue-instance
inventory, a reaction-site schema and a selector configuration. It converts
eligible inventory rows into chemistry-neutral reactive-site records carrying
site ID, chain ID, chain-sequence index, CRU/CU indices, source state, reactive
atom identity, site-equivalence class and real coordinates. Candidate edges and
selected pairs should likewise use site IDs, never residue-name assumptions.

The reusable v5 behavior comprises dimensional MIC control, vectorized
inter-chain distance-window construction, per-chain-pair candidate-pool
preservation, membrane-relative z framing, availability-aware bin targets,
floor/ceiling endpoint quotas, endpoint uniqueness, selected-site sequence
spacing, the deficit-first chain-driven search, randomized quota trials,
chain-pair/partner constraints, sequence/xy/z balance, local clustering and
distance scoring, and detailed selection/balance reports. Randomness should be
owned by a local seeded generator rather than global state, and production mode
must reject missing coordinates instead of falling back to proxy positions.

For the first system181 validation, the explicit run configuration should
preserve the reference settings: source hash fixed above; `N01:N2` precursor
sites corresponding to CU1-CU8; 120 links; xy MIC only; explicit 10-50 A trial
distance window; minimum selected-site sequence spacing 3; 5x5 xy bins; about
2 nm per z bin; 12 raw seeds; 80 quota trials; 24 endpoints per chain; pair
coverage at least 40; partner degree at least 7; and pair count at most 5. These
are a system181 benchmark configuration, not hidden generic defaults.

The first implementation/validation boundary remains selector-only. It should
write eligible sites, candidate edges (or a count/hash when too large), selected
pairs/endpoints, chain/chain-pair/sequence/spatial metrics, configuration and
source hashes, deterministic-replay evidence, and an accepted/rejected audit.
The selected network is then an immutable input to a separate metadata-driven
reaction-application stage.

### 2026-08-20 - Selector boundary does not remove downstream chemistry

The statement that chloride insertion, `specbond`/`pdb2gmx`, and
LAMMPS/GROMACS processing do not belong in the selector means separation of
modules, not removal from the end-to-end workflow. The required chain is:
generic balanced selector; metadata-driven reaction application; counterion
insertion; endpoint reimaging and `pdb2gmx`/specbond construction; exact
topology/parameter/charge gates; xpoly LAMMPS/GROMACS geometry cleanup; formal
GROMACS annealing; and final membrane QC/selection.

For current system181, each selected ordinary `N01` becomes `B01`, one `XLK` is
inserted between the two selected branch sites, and the required bonds are
`B01_A:N2-XLK:CX1` and `B01_B:N2-XLK:CX16`. The actual rounded RTP charge
partition is `q(N01)=0.000`, `q(B01)=+1.020`, and `q(XLK)=-0.040` e. Therefore
the event charge change is `2*(+1.020)+(-0.040)-2*0.000=+2.000` e and exactly two
chlorides are required per event; 120 links require 240 chlorides. This must be
computed from the whole reaction-state transformation rather than assuming the
standalone `XLK` residue itself carries +2 e.

After ions and crosslinker coordinates are inserted, the two expected
specbonds must be materialized by `pdb2gmx` and audited exactly, including
cross-special-bond improper assignments and missing parameters. Because raw
placement can create overlaps, distorted bonds/angles and ring piercing, an
accepted topology must then enter the validated xpoly cleanup loop using
LAMMPS soft processing and GROMACS ordinary EM/final QC. The formal dry-membrane
annealing and distribution QC follow cleanup. These are mandatory downstream
stages even though the selector itself remains a pure, coordinate-preserving
network-selection component.

### 2026-08-20 - Generic endpoint placement versus periodic reimaging

`CX1`, `CX16`, and `N2` are system181-specific atom names, not generic xpoly
logic. The reaction schema must explicitly map each crosslinker endpoint atom
to the corresponding attachment atom in a selected branch-residue product
state. For system181 that mapping is `XLK:CX1 -> B01_A:N2` and
`XLK:CX16 -> B01_B:N2`; another chemistry may use entirely different names,
elements, bond orders, equilibrium distances, or more than two endpoint
mappings.

Crosslinker placement and periodic reimaging are separate operations. Placement
rigidly rotates/translates a prebuilt crosslinker conformer so its endpoint
vector and midpoint match the two selected branch attachment sites, with each
new bond placed near its chemistry-defined reference length. Reimaging changes
only the periodic representation by adding or subtracting whole xy box vectors;
it must not alter MIC geometry. In a 5.0 nm x-periodic box, an attachment atom
at x=0.10 nm and an endpoint at x=4.95 nm are 4.85 nm apart in the written
coordinates but only 0.15 nm apart under MIC. Writing the equivalent endpoint
image at x=-0.05 nm makes the direct separation 0.15 nm and allows a robust
`pdb2gmx` special-bond search. No z reimaging is permitted for the 2D membrane.

The legacy v5 helper reimages individual endpoint atoms for the
`pdb2gmx`-facing PDB. That behavior is useful evidence but should not be copied
unchanged into the generic implementation because independent endpoint moves
can distort bonds within the crosslinker. Generic xpoly should unwrap/reimage
the complete crosslinker or the appropriate connected component consistently
whenever a consistent global image exists. A multiply crosslinked periodic
network may not admit one global image in which every reacting pair is directly
close. In that case an endpoint-adjusted PDB may be used strictly as a temporary
`pdb2gmx` recognition representation; after topology construction, topology
atom order must be projected onto the original physically consistent insertion
coordinates. The endpoint-adjusted recognition coordinates must never be sent
directly to cleanup or dynamics. Reimaging is needed only when an attachment
pair is close under xy MIC but not in the written Cartesian image. If the pair
is not close under MIC, reimaging cannot repair it and placement has failed.

The resulting reaction-application sequence is: resolve endpoint/attachment
pairs from metadata; place the whole crosslinker; choose a molecule-consistent
xy image for both branch-linker interfaces; verify direct and MIC distances and
z behavior; run `pdb2gmx`; and audit the exact expected special bonds. Wrapping
all atoms independently into the primary box is explicitly forbidden because
it can split bonded molecules across periodic boundaries.

### 2026-08-20 - Next implementation milestone: standalone selector

The next implementation milestone is a standalone, chemistry-metadata-driven
balanced 2D selector tested on the relaxed uncrosslinked system181 membrane.
It must read coordinates and a residue/site inventory without changing either,
resolve eligible branch precursor sites from reaction metadata rather than
hard-coded residue or atom names, construct candidate pairs using xy MIC only,
and select exactly 120 inter-chain pairs subject to endpoint uniqueness,
per-chain balance, chain-pair diversity, sequence separation, local-z balance,
and xy/z spatial coverage. Its outputs are immutable selected-pair input for a
later reaction-application module, not an already crosslinked structure.

Validation must include deterministic replay, exact endpoint and link counts,
no same-chain or duplicate-endpoint selections, no z-PBC links, distance-window
compliance, per-chain endpoint counts, chain-pair coverage/degree/max-count,
sequence-spacing checks, and xy/z distribution metrics. The selector should be
compared against the established v5 system181 behavior while keeping the v5
implementation and all historical outputs unchanged. Crosslinker placement,
counterion insertion, `pdb2gmx`/specbond construction, and structural cleanup
begin only after this selector gate passes.

### 2026-08-20 - Preserve the complete v5 uniformity behavior

The generalized selector must preserve the complete uniformity behavior of
`Algorithms_for_building_2D_membrane/xlink_full_pipeline_v5.py`; retaining only
a few final summary thresholds is insufficient. The v5 implementation is the
behavioral specification. Generalization may replace fixed `2R/N2` chemistry
discovery with reaction metadata and may reorganize code into testable modules,
but it must not silently remove or weaken any candidate-pool, distribution,
search, repair, scoring, hard-gate, feasibility, or reporting behavior.

The preserved rule families include: inter-chain distance-window candidates
under configurable-dimensional MIC; per-chain-pair candidate-pool protection;
membrane-relative quantile-based z framing; availability-aware endpoint-z
targets and caps; balanced exact chain endpoint quotas; residue/sequence
spacing and chain-sequence bins; xy midpoint bins; z midpoint and endpoint
bins; chain-pair count, coverage, and partner-degree controls; local crosslink
center separation/clustering; distance and distribution penalties; deficit-first
chain-driven search; randomized quota trials; z-balanced pool augmentation;
targeted tail repair/local rebuilding; matching and topology fallback policies;
infeasibility checks; refusal to return quota-breaking partial selections; and
the complete selection/balance reports. All CLI options and `XLINK_*`
configuration knobs that affect these behaviors require an explicit mapping in
the generalized configuration schema.

Before implementation is accepted, xpoly must produce a versioned v5 behavior
inventory and a configuration crosswalk, followed by differential tests on the
same system181 source, seed, and effective parameters. Tests need not demand
identical selected pairs if implementation ordering changes, but they must
demonstrate equal hard constraints and no regression in the full set of v5
uniformity metrics. Any intentionally changed rule requires an explicit audit
entry and separate user approval; absence from the new report is not evidence
that a rule was preserved.

### 2026-08-20 - Other v5 requirements and migration boundaries

`xlink_full_pipeline_v5.py` is more than a selector. Its additional reusable
requirements include strict input/template validation; early feasibility
rejection; exact requested-link completion with no partial-network fallback;
deterministic seeded trials; required local-neighbor and atom-identity checks;
collision-free atom/residue/serial remapping; preservation and reconstruction
of connectivity; unambiguous endpoint-to-target mapping; endpoint distance and
wrong-target conflict checks; complete insertion/failure/specbond audit files;
periodic-image handling for `pdb2gmx`; counterion insertion; and refusal by the
caller to accept a topology unless all expected special bonds are present.
Units, PBC dimensions, source hashes, seeds, effective parameters, and all
failure reasons must be explicit in the generalized audit.

The production caller adds requirements outside the Python file itself: run
multiple raw selection trials with varied seeds and lower distance bounds;
prescreen and rank complete selector reports; rerun the full reaction stage in
that order; accept only `missing=0`; and regenerate another round when no raw
candidate survives. These orchestration rules must be represented separately
from the pure selector API.

The v5 reaction chemistry is legacy-system-specific and is not a generic rule:
it removes two selected `2R` residues, renames four neighboring residues to
`2CU/2CD`, inserts one four-ended `2C5`, and connects `C01-C04` to neighboring
backbone atoms. Current system181 instead retains/converts two selected branch
residues and connects two metadata-defined branch attachment atoms to two
metadata-defined crosslinker endpoints. The generic reaction module must retain
the validation invariants of v5 while replacing those fixed names and topology
transformations with an explicit reaction schema.

Behavioral preservation does not mean copying known implementation hazards.
The migration audit must specifically test dimensional PBC consistency in all
distance checks, per-insertion template connectivity rather than serial-key
collisions across repeated templates, exact atom-level fallback matching,
subprocess return-code handling, and separation of temporary `pdb2gmx`
recognition coordinates from physical cleanup coordinates. A legacy behavior
that contradicts xy-only membrane physics or corrupts connectivity is a bug to
fix with a documented regression test, not a requirement to preserve.

### 2026-08-20 - Selector, reaction application, and topology gate implementation

The first generic system181 crosslink construction path is now implemented in
three separate modules. `v5_balanced_selector.py` discovers eligible sites from
reaction metadata and delegates the complete search and balance behavior to the
pinned v5 reference implementation. `reaction_application.py` converts the
selected `N01` states to `B01`, places one prebuilt `XLK` conformer for every
selected pair, and records every endpoint mapping. `crosslink_topology_gate.py`
runs the existing robust xpoly `pdb2gmx`/specbond gate, restores the physical
insertion coordinates after the temporary recognition representation, adds
counterions, and validates the neutralized topology. The legacy v5 script and
all prior validated outputs remain unchanged.

The real 11 ns relaxed system181 dry membrane was used, with source SHA256
`861553af0854467a1806ff9ef80529879c942e886e954aff912fed75ad24455f`.
The selector found 1,200 eligible sites and 45,000 candidate pairs, then chose
exactly 120 links and 240 unique endpoints. Every chain has 24 endpoints
(`chain_endpoint_cv=0`), all 45 possible chain pairs are represented,
`min_partner_degree=9`, `chain_pair_max=4`, minimum selected sequence spacing is
3, and same-chain/duplicate-endpoint counts are zero. PBC is xy-only and no
z-periodic link is allowed. Repeating the run with seed 1009179 produced a
byte-identical `selected_pairs.csv` with SHA256
`16cc6a4b09c531a390af192e73987d61d0a15df428883642ecd28e3b6e3e585a`.

Reaction application produced 120 `XLK` residues, 240 `N01 -> B01` state
changes, 240 endpoint mappings, and 32,360 atoms. Both branch-linker endpoint
distances match the specbond target to the recorded coordinate precision; the
minimum distance to a wrong branch target is 2.776625 A. The topology gate then
completed `pdb2gmx` and `grompp` with return code zero, found zero missing force
field parameters, matched all 240 expected special bonds with none missing,
added all 240 cross-special-bond impropers with no failures, and found no
missing or unexpected improper assignments among 8,040 written impropers. The
charged polymer network is exactly +240.000 e; addition of 240 chloride ions
gives an audited expanded-system charge of exactly `0.000 e`, and the
neutralized `grompp` gate also reports zero missing parameters.

Counterion clearance is deliberately not a hard topology criterion. Placement
first attempts 0.35 and 0.30 nm clearance, but may fall back through 0.10 nm to
a 0.001 nm guard that only prevents numerically identical coordinates. Close
polymer-ion and ion-ion contacts are acceptable at this raw stage because the
required xpoly soft cleanup is responsible for resolving overlap. The audit
therefore records the chosen clearance and explicitly marks soft cleanup as
required.

The concise regression report is
`runs/system181_v5_generalized_20260820/selector_reaction_topology_regression.json`;
all 27 hard checks pass. The added and related unit-test set reports 27 passed.
This result proves selector, reaction application, topology, special-bond,
improper, parameter-completeness, and neutrality readiness. It does not claim
that the raw inserted structure has passed bond/angle/piercing QC: the existing
xpoly LAMMPS/GROMACS soft cleanup loop is the next stage.

### 2026-08-20 - LAMMPS cleanup input after the topology gate

The system181 selector/reaction/topology run does not yet contain a static
LAMMPS input file because the accepted xpoly cleanup driver generates it only
when initial geometry QC finds a defect. The cleanup input pair is the
counterion-neutralized `system181_v5_selected_CL240.gro` and its matching
`system181_v5_selected_CL240.top`. Before LAMMPS, xpoly performs local bonded
geometry repair, xy bonded-image repair, and z-safe coordinate preparation.
InterMol then converts the repaired GROMACS coordinates/topology into a LAMMPS
`.lmp` data file and a reference `.input`; xpoly extracts the InterMol bonded
styles and writes the actual `<round>_soft.input` in that round's `_intermol`
directory.

The current mainline profile is `nve_limit`, not the old long high-temperature
NPT profile. Its effective settings are `units real`, `atom_style full`,
periodic xyz boundaries, `comm_modify cutoff 40.0`, InterMol-derived bond,
angle, dihedral, improper and special-bond styles, `pair_style soft 2.5`,
`pair_coeff * * 20.0`, an initial CG minimization, 300 K velocity creation,
`fix nve/limit 0.05`, 5,000 steps, and a final CG minimization. Walls are off.
LAMMPS is initially serial (`lammps_np=1`) because severely distorted raw
crosslink geometries can exceed a domain-decomposition subdomain and produce
false missing-bond communication errors. After the structure is compact enough,
ordinary GROMACS EM can use the configured GPU and CPU threads.

Counterion overlap is not a reason to reject this cleanup input. The chloride
placement clearance is advisory, and close contacts are intentionally delegated
to the soft stage. Exact duplicate coordinates remain forbidden to avoid a
numerical singularity.

### 2026-08-20 - Exact neutral-charge accounting correction

The first topology audit displayed `-1.2363443602225743e-11 e` after adding 240
chlorides. This was not a chemical residual charge. The charge reader had
accumulated 32,360 decimal topology charges using binary floating-point
addition. Independent `Decimal` summation gives: 240 `B01` residues contribute
`+244.800 e`, 120 `XLK` residues contribute `-4.800 e`, all other polymer
residues contribute `0.000 e`, and the polymer network is therefore exactly
`+240.000 e`. The 240 chloride ions contribute exactly `-240 e`, so the full
system is exactly neutral.

`_topology_total_charge()` now accumulates textual topology charges with
decimal arithmetic before returning the result. The regenerated topology audit
reports `neutralized_total_charge_e=0.0`; all 27 regression gates and all 27
related unit tests pass.

### 2026-08-20 - InterMol path embedded in make_dry_membrane.sh

`Algorithms_for_building_2D_membrane/make_dry_membrane.sh` has its own complete
GROMACS-to-LAMMPS conversion path. It writes a bundled `convert.py` containing
the InterMol command-line conversion implementation and importing
`intermol.gromacs`, `intermol.lammps`, and the other InterMol backends. For each
accepted crosslink candidate it runs `python convert.py --gro_in conf.gro
topol.top --lammps`. InterMol reads both coordinates and the complete GROMACS
topology, chooses the default output prefix `conf_converted`, and writes
`conf_converted.input` together with the referenced `conf_converted.lmp` data
file. The workflow hard-fails or skips that candidate if conversion fails or
the `.lmp` file is absent.

The original membrane workflow then uses its separately authored
`soft_eq.input`, rather than directly running the InterMol-generated input.
That file reads `conf_converted.lmp`, applies the selected soft nonbonded model,
z walls, CG minimization, 1000 K xy-coupled NPT, and final CG minimization. The
script first repairs the LAMMPS z bounds and audits out-of-box atoms and direct
and MIC bond lengths. It runs LAMMPS through the configured MPI environment,
checks output completeness, converts `soft_min.lammps-data` back to GRO through
ASE, recenters z, and continues with GROMACS EM and annealing.

This is distinct from the current reusable xpoly cleanup driver. That driver
uses `run_intermol_compat.py`, extracts the actual bonded style declarations
from InterMol's generated input, and writes a QC-loop-specific `nve_limit` soft
input. The embedded membrane path is the correct behavioral reference for the
formal membrane construction stage, while the xpoly path is safer for generic
chemistries because it does not hard-code the bonded style declarations. A
generalized integration should retain the membrane sequence and walls/box/QC
handling, but source bonded styles and topology terms from the InterMol output
instead of assuming the original fixed chemistry.

### 2026-08-20 - system181 make_dry-style cleanup validation

An isolated cleanup run was completed in
`runs/system181_make_dry_cleanup_20260820/formal/` using the neutralized
system181 topology-gate output with 120 crosslinkers and 240 chloride ions.
InterMol converted the full GROMACS topology, and the known-good conda LAMMPS
installation ran with 8 MPI ranks. The original membrane profile was retained:
InterMol-derived bonded styles, `pair_style soft 1.0`, amplitude 5.0, z walls,
initial CG, 200 ps at 1000 K with xy-coupled NPT, and final CG. LAMMPS completed
in 25:09 without lost atoms, missing bond atoms, or dangerous builds.

The first post-LAMMPS GPU plus 8-CPU GROMACS 2D EM converged, but strict QC
still found 52 bond failures and 8 ring piercings. Therefore successful engine
termination was not treated as cleanup success. The established xpoly
push-ring, local-bond, bonded-image, short-soft, and ordinary-EM loop reduced
the structure to zero bond failures, zero angle failures, and zero piercings.
Because that generic loop temporarily used xyz periodicity, bonded z images
were then unwrapped and restored before a final `pbc=xy` GROMACS EM.

The accepted final structure is `final_2D_em.gro`. It has Fmax 431.944 kJ
mol-1 nm-1, zero missing bond/angle parameters, zero bond failures, zero angle
failures, zero all-bond piercings, zero z-crossing bonds, and zero out-of-box
atoms. An independent six-atom fit found zero planarity failures among 1,500
complete aromatic rings; the maximum complete-ring out-of-plane distance is
0.077 A.

The discussion also corrected the planarity policy. A 0.25 A local improper
deviation is too strict as a universal hard gate for a highly crosslinked,
charged, sterically crowded network. The final structure has 21 such local
improper deviations, maximum 0.395 A, mainly involving main-chain or
crosslinker substituent directions. Since OPLS improper potentials have finite
stiffness and all complete rings remain planar, these are retained as warnings.
Hard gates remain missing improper assignments, clearly nonplanar complete
rings, bad bonds/angles, piercing, z-crossing bonds, out-of-box atoms, and force
nonconvergence. The complete record is in
`runs/system181_make_dry_cleanup_20260820/formal/CLEANUP_REPORT.md` and
`final_2D_cleanup_audit.json`.

The shared QC now resolves `ffnonbonded.itp` and `ffbonded.itp` from the actual
`forcefield.itp` include in `topol.top`, instead of assuming a local
`10Q5.ff/` directory. This fixes generated-force-field QC without altering any
parameter or threshold. After the connectivity tests described below, the
relevant full xpoly test suite reports 30 passed.

### 2026-08-20 - Non-chloride network connectivity is a hard gate

A crosslinked product must be one covalently connected network after free
counterions are excluded. A graph-theory connectivity audit was therefore
added to the topology QC: atoms are graph nodes, topology bonds are edges, and
specified free-ion residue names are removed before a deterministic BFS finds
connected components. The check is linear in the number of atoms plus bonds.
For the current 32,360-node and 33,970-edge network, multiprocessing would add
more serialization and merge overhead than useful work; parallel execution is
reserved for high-cardinality independent geometry tests such as bond-ring
piercing detection.

The audit was run against
`final_2D_em_xy_unwrapped_visualization.gro` and the matching `topol.top`.
Exactly 240 `CL` atoms were excluded. All 32,360 remaining atoms belong to one
connected component, the largest-component fraction is 1.0, and no atom is
isolated or absent from the coordinate file. All 120 `XLK` residues have
exactly two external covalent bonds and none is dangling or unincorporated.
The result is recorded in `final_network_connectivity_audit.json` and is now a
hard condition of `final_2D_cleanup_audit.json`, which remains accepted. Two
unit tests cover connected and disconnected examples; the full xpoly suite now
reports 30 passed.

### 2026-08-20 - Internalized dry 2D membrane construction sequence

The system181 validation establishes the current xpoly sequence for a dry 2D
crosslinked membrane. Generate chemistry-specific RTP/force-field/specbond
files first; generate PolyConf-compatible residue PDB templates whose atom
names and ports match the RTP; build each chain; insert all chains without any
atom crossing the upper or lower z boundary; build the uncrosslinked topology;
and perform the first dry EM and long annealing. Crosslink sites are then chosen
with the full xy-only balanced selector, crosslinkers are placed at the two
branch-residue attachment atoms, product states and special bonds are built,
the required counterions are added, and topology/parameter/special-bond gates
are run before structural relaxation.

Post-reaction cleanup combines the membrane profile and the reusable xpoly
repair loop. InterMol transfers the complete GROMACS bonded force field to
LAMMPS; the membrane soft profile uses z walls and 1000 K xy-coupled NPT; xpoly
then repairs residual long bonds and all-bond ring piercings and performs
ordinary GPU GROMACS EM. A generic repair may temporarily use xyz periodicity,
so bonded z images must be restored before the final `pbc=xy` GROMACS EM.
Acceptance requires zero missing parameters, bad bonds, bad angles, all-bond
ring piercings, z-crossing bonds, and out-of-box atoms; complete aromatic rings
must remain physically planar; force convergence must pass; and, after free
counterions are excluded, every non-ion atom must belong to one connected
covalent component. Local finite-stiffness improper deviations are warnings
when complete rings remain planar.

This sequence is validated end to end for system181. Its chemistry-independent
implementation is now clear, but portability still needs explicit regression
on systems 271 and 361 rather than being assumed from one membrane chemistry.

The successful experience has also been promoted into the standalone reusable
playbook `docs/dry_2d_membrane_playbook.md`. Future membrane work should use
that document as the execution and review checklist, while the dated discussion
entries remain the detailed decision history.

### 2026-08-20 - Portability goal for systems 271 and 361

`goal_20260820_0.md` was created to apply the validated system181 playbook to
systems 271 and 361. The goal requires new, isolated builds from audited
chemistry packages; the historical 271/361 coordinates are diagnostic
references only. Both systems must independently pass the complete chain,
selector, reaction, topology, charge, InterMol/LAMMPS, xpoly repair, 2D image,
geometry, complete-ring, force, and non-chloride single-component gates before
the goal can be marked complete. System-specific chemistry conditionals are
forbidden, and a system181/271/361 comparison audit is required.

### 2026-08-20 - System271/System361 chemistry projection and new dry builds

The portability run is isolated under
`runs/dry2d_271_361_playbook_20260820/`. Normalized-SMILES projection proves
that systems 181, 271, and 361 share the same three CU chemistries, branch
product, crosslinker, charge constraints, RTP states, and bonded/nonbonded
parameter tables. Their CRU sequences differ only in multiplicity: system271
maps to `N00,N00,N01x7,N02`, while system361 maps to
`N00x3,N01x6,N02`. Branch-eligible indices remain target metadata (`2..8`
and `3..8`, respectively), not hard-coded chemistry branches. Critical source
force-field and PolyConf-template SHA-256 values are recorded in each target's
chemistry projection audit.

A generalized PolyConf dry builder now accepts a data configuration rather
than a system number. It reorders each construction template to the target
RTP `[ atoms ]` order before chain assembly, preserves element-aware polymer
ports, builds the full chain, validates every inter-CU junction, and packs
whole chains with random 3D rigid-body rotations. Packing uses xy MIC for
interchain clearance and direct z boundaries. System271's new chain has 2,837
atoms and system361's has 3,122 atoms; each has 150 CUs, 149/149 valid
junctions near 1.53 A, zero guide atoms, and zero RTP-order mismatches.
Independent `pdb2gmx` probes produced neutral, parameter-complete single-chain
topologies. New 10-chain boxes contain 28,370 and 31,220 atoms, respectively,
with all 1,500 CUs inside z and minimum interchain distances of 0.2668 and
0.3028 nm.

The selector, reaction application, topology/counterion gate, post-annealing
QC, and make-dry cleanup wrappers were generalized without replacing the old
system181 wrappers. The cleanup runner now has an explicit bonded-z-image box
restore stage before final `pbc=xy` EM, and connectivity residue names are
CLI inputs. Chloride clearance uses xy periodicity and direct z distance.
Incomplete topology-package reuse is rejected when the cross-special-bond
improper template is absent; the accepted source is the fully validated
system181 generalized package. The current test suite passes 33/33.

System271 first dry minimization converged in 1,856 steepest-descent steps to
Fmax 489.458 kJ mol-1 nm-1. Its established 11 ns first dry annealing is in
progress; system361 will run the same formal stage after system271 completes.

### 2026-08-20 - System271 portability result and image-restoration correction

System271 has now passed the complete new-build dry-2D workflow. The formal
11 ns uncrosslinked anneal fed a deterministic 120-link selector with 240
unique endpoints, endpoint CV 0, all 45 chain pairs represented, minimum
partner degree 9, and no z-periodic link. Reaction/topology construction wrote
120 XLK residues, 240 B01 states, 240 special bonds, and 240 cross-special-bond
impropers. Decimal accounting gives polymer charge +240.000 e and, after 240
chlorides, total charge exactly 0.000 e with zero missing parameters.

The 8-rank make_dry-style InterMol/LAMMPS stage completed its 200 ps 1000 K
xy-coupled soft NPT with no lost atoms, missing bond atoms, numerical errors,
or dangerous builds. The first ordinary EM retained 80 bad bonds and 13
piercings, so the xpoly loop pushed the pierced rings and the short InterMol
soft stage returned the structure to zero bad bonds and zero piercings. A
restartable `--repair-pre-em-gro` input now permits resuming only from a
pre-EM structure that independently passes bond, angle, parameter, and
all-bond piercing QC.

CPU-only intermediate L-BFGS was prohibitively slow with LJ-PME and remained
slow with electrostatic PME. Its explicitly audited fallback now uses
Coulomb/LJ cut-offs and emtol 400 only for the intermediate return from the
soft potential. The established default/GPU profile is unchanged, and final
acceptance still uses pbc=xy PME. A false GPU-used audit caused by generic GPU
text in the GROMACS banner was corrected: GPU use can only be true when it was
requested and the runtime log confirms it.

The first final-2D attempt exposed a real z-image bug. The restore helper had
only traversed bonded images when the temporary box was smaller than the
original box. System271's temporary box was larger, yet one XLK interaction
spanned 13.751 nm directly in z. Restoration now always detects topology-graph
z images, regardless of box-size ordering, and validates with xy MIC plus
direct z. It shifted 1,217 bonded images; the maximum restored bond distance
was 0.1794 nm. The final pbc=xy PME EM then passed at Fmax 492.418 kJ mol-1
nm-1 with zero bad bonds, bad angles, all-bond piercings, z crossings,
out-of-box atoms, or complete-ring planarity failures. After excluding 240
chlorides, all 35,210 network atoms form one component and every XLK has two
external bonds. The visualization-only xy-unwrapped copy is now generated
after final EM, while connectivity is audited against production
`final_2D_em.gro`.

System361 has a valid L-BFGS-rescued first-dry EM structure and an annealing
checkpoint at step 600. Its formal 11 ns continuation requires GPU access;
the CPU rate extrapolates to approximately 25 days. The Codex execution
environment rejected sandbox escape because its approval usage limit was
reached, so no indirect workaround is used. Exact checksums and the resume
command are recorded in the run's `first_dry_annealing_blocker_audit.json`.
## 2026-08-20: first-dry QC precision and system271 selector diagnostic

- The formal system271 first-dry source is being generated by the established
  11 ns GROMACS annealing schedule; the post-annealing selector must use that
  completed `annealing.gro`, not the pre-annealing EM structure.
- GRO coordinates have 0.001 nm precision. For first-dry QC only, an
  out-of-box tolerance of 0.00051 nm is used so a coordinate rounded onto the
  upper box face is not misclassified as a physical boundary crossing. The
  tolerance is written into the JSON audit. Final crosslinked membrane QC keeps
  its existing strict policy.
- The tolerance change passes a copied system181 first-dry regression and a
  dedicated unit test. The full xpoly suite now has 35 passing tests.
- A system271 selector diagnostic on pre-annealing `opt.gro` completed its site
  inventory but was stopped after the strict v5 search ran far longer than the
  accepted system181 baseline. It is not acceptance evidence. Formal selector
  and same-seed replay will be run from the completed 11 ns structure.

### 2026-08-20 - Systems271 and 361 portability regression completed

Both target systems now pass the complete new-build dry-2D workflow under
`runs/dry2d_271_361_playbook_20260820/`. System361's earlier GPU-permission
blocker was resolved by resuming its existing checkpoint. The formal 11 ns run
finished with one MPI rank, eight OpenMP threads, and PP/PME/bonded work on GPU;
the actual finishing command and command-source stdout are now selected by the
audit instead of retaining an earlier CPU-attempt command from `annealing.log`.
The historical blocker audit remains unchanged and a separate resolution audit
records the final coordinate/checkpoint/TPR checksums.

The formal system361 selector produced exactly 120 links and 240 unique
endpoints with endpoint CV 0, 42 chain pairs, minimum partner degree 7, maximum
five links per pair, no same-chain links, and no z-periodic links. Same-seed
replay was byte-identical. Reaction/topology construction produced 240 `B01`
states, 120 `XLK`, 240 special bonds, and 240 cross-special-bond impropers.
Decimal charge accounting gives +240.000 e before and exactly 0.000 e after
adding 240 chlorides, with no missing parameters.

System361's eight-rank InterMol/LAMMPS stage completed the full 200 ps, 1000 K,
xy-coupled soft-NPT profile in 25:29 with zero lost atoms, missing bonded atoms,
nonnumeric errors, or dangerous builds. The first ordinary EM reached Fmax
472.646 but still contained 122 bad bonds and 20 all-bond ring piercings, so it
was correctly rejected. One push-ring plus short-soft repair round cleared the
20 piercings and all temporary bond failures. GPU L-BFGS then reached Fmax
97.817. After bonded-z-image restoration, final pbc=xy EM reached Fmax 492.801
kJ mol-1 nm-1 with zero missing parameters, bad bonds, bad angles, piercings,
z crossings, out-of-box atoms, or complete-ring planarity failures. The 38
finite-stiffness local improper deviations remain audited warnings. Excluding
240 chlorides, all 38,060 network atoms form one component and all 120 `XLK`
residues have exactly two external bonds. The final GRO SHA256 is
`3239101547492d18513439c9ad0603c10a9ef9780180335378de67d319063a57`.

Together with system271 (Fmax 492.418; 35,210/35,210 non-chloride atoms in one
component; final SHA256
`2645ba61554e99727c156e301fffbe550215e86dd6b6deaf05a58d746e8184dd`),
this demonstrates that the generalized path is portable across the 181, 271,
and 361 CRU compositions without system-name chemistry conditionals. The
formal comparison is in
`runs/dry2d_271_361_playbook_20260820/comparison/`.

Long production LAMMPS inputs now write rotating restart files every 10,000
steps. A `collect-lammps` stage can validate and convert an already completed
external run if the Python driver is interrupted after LAMMPS finishes, without
repeating the 200 ps trajectory. Restart policy and LAMMPS version are parsed
from the run itself, so old runs without restart commands are not mislabeled.

### 2026-08-20 - Freeze the validated dry-2D workflow as a baseline

After systems181, 271, and 361 all passed the same formal hard gates, the
current dry-2D construction path is suitable to freeze as a validated baseline.
The frozen scope includes metadata-driven PolyConf templates, strict dry-chain
packing, first dry EM plus 11 ns annealing, deterministic balanced xy-only
selection, reaction/specbond/topology/Decimal-charge gates, counterion
insertion, InterMol/LAMMPS make_dry cleanup, residual all-bond piercing repair,
bonded-z-image restoration, final pbc=xy GROMACS EM, complete geometry QC, and
non-ion graph connectivity QC.

"Frozen" means that future experiments must not edit this validated path in
place. New chemistry modes, alternative selectors, reaction-template network
builders, RESP policies, force fields, or cleanup algorithms should be added
behind new modules/options and compared against the frozen 181/271/361
regression set. A change may be promoted into the baseline only after all
existing tests and formal hard gates still pass and its audit provenance is
updated. This does not claim that every chemistry-input, RESP, or force-field
generation case is complete; the freeze applies to the currently validated
dry-2D membrane construction and cleanup contract.

### 2026-08-20 - Baseline snapshot materialized and independently tested

The validated contract was materialized as the versioned baseline
`baselines/dry2d-v1.0.0-20260820/`. It preserves the original workspace
hierarchy inside `source/`: the mainline remains under
`source/xpoly_mainline_20260718/`, while source-only `pe_cc_smoke/` cleanup
helpers and `Algorithms_for_building_2D_membrane/` references remain its
siblings. Large helper run directories and trajectories were deliberately not
duplicated.

The frozen-source copy was tested from its own mainline directory with Python
bytecode and pytest cache creation disabled. All 43 tests passed. Final GRO and
topology files plus essential audits for systems181, 271, and 361 are embedded
under `evidence/`; authoritative external run artifacts are covered by a
separate checksum manifest. The baseline has its own content manifest and is
made read-only after verification. Future work must create a new version
instead of editing this baseline in place.

### 2026-08-21 - Recovered input contract for the system181 membrane

The system181 chemistry input uses one ordered 10-CU CRU: CU0 is the
zwitterionic pyridinium-sulfonate CU, CU1-CU8 are equivalent neutral
vinylpyridine-like CUs, and CU9 is the styrene-like terminal CU in each CRU.
Only indices 1-8 are branch-eligible. The branch residue has chain ports 1/2
and pyridine-N crosslink port 3; the linker has branch-A/branch-B ports 1/2.
All ten retained ordinary CU charges are zero, all directional RESP caps are
`C[*]`, chain end caps are H, and the retained
`branch_A + XLINK + branch_B` product charge is +2.

The chemistry-package CLI and the membrane-scale controls are separate input
layers. The former does not itself specify chain count, DP, crosslink count,
counterions, packing box, or selector seed. The validated membrane layer used
10 chains, 150 CUs per chain (15 ten-CU CRUs), 120 crosslinks, and 240 chloride
counterions. The uncrosslinked packed box was 34.64322 x 34.64322 x 12.0 nm.
The formal balanced selector used seed 1009179, xy periodicity only, no
z-periodic crosslinks, and the full audited v5 balance constraints recorded in
`runs/system181_v5_generalized_20260820/selector_seed_1009179/selector_config_effective.json`.

### 2026-08-21 - Proposed heteroaromatic replacement for system181

The corrected input changes CU0 to the five-membered zwitterionic
imidazolium-sulfonate CU
`[*]C(n1c[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]`. CU1-CU8 are neutral
five-membered N-substituted imidazole-like CUs represented by
`[*]C(n1cncc1)C[*]`. CU9 is the neutral N-substituted pyrrole-like CU
`[*]C(n1cccc1)C[*]`. RDKit parses and sanitizes all proposed CU, branch, and
linker strings successfully; every heteroaromatic ring contains five atoms.

The ordinary/branch reaction mapping is chemically and graphically
consistent: in the ordinary imidazole-like CU, the first aromatic N is bonded
to the polymer-backbone carbon and the second aromatic N is neutral; in
`[*:1]C(n1c[n+]([*:3])cc1)C[*:2]`, that second N becomes `[n+]` and port 3
connects it to the linker. Two such branch conversions therefore retain the
specified crosslinked-product charge of +2. In CU0, the corresponding second
imidazole N is already `[n+]` and bears the five-carbon N-to-sulfonate side
chain encoded by `CCCCCS(=O)(=O)[O-]`, whose sulfonate is -1; CU0 is therefore
internally +1/-1 and net neutral. CU9 is
also neutral, so all ten `--CU-charge 0` entries remain internally consistent.

This input defines new chemistry despite retaining the label `181`. It must
receive new CU/state RESP calculations, CRU-neighborhood Foyer typing,
GROMACS parameter mapping, graph-derived improper assignments, RTP/specbond
generation, and completeness audits. The force-field/RTP package from the
previous pyridine/styrene system181 must not be reused. The new output path
`runs/system181_2d_membrane_20260821/package` correctly avoids overwriting the
validated 2026-08-20 baseline.

All six chemistry tokens in this corrected input (CU0, the shared CU1-CU8,
CU9, branching residue, crosslinker, and the inner `C[*]` RESP cap) pass RDKit
parsing and sanitization. Their formal charges are respectively 0, 0, 0, +1,
0, and 0. CU0/CU1-CU8/CU9/branch each contain one five-membered aromatic ring;
the crosslinker is acyclic. The two unnumbered CU ports are intentionally
normalized left-to-right by xpoly, while branch ports 1/2/3 and linker ports
1/2 are explicitly mapped.

### 2026-08-21 - Heteroaromatic 271 and 361 input series

The corrected heteroaromatic 181 chemistry extends compositionally to 271 and
361 without changing the reaction template. In this naming convention, 271
contains two zwitterionic imidazolium-sulfonate CUs, seven neutral
N-substituted imidazole CUs, and one N-substituted pyrrole CU per 10-CU CRU;
its eligible indices are 2-8. System361 contains three, six, and one of those
CU classes respectively; its eligible indices are 3-8.

All CU strings in both inputs pass RDKit parsing/sanitization and each CU has
formal net charge zero. With 10 chains, 150 CUs per chain, and 15 CRUs per
chain, system271 has 1,050 eligible branch sites and system361 has 900. Both
comfortably provide the 240 unique endpoints required for 120 crosslinks. The
same +2 retained crosslinked-product charge and 240 chloride counterions apply.
Both systems require newly generated RESP/type/RTP/specbond packages and must
not reuse the frozen pyridine/styrene 271/361 chemistry packages.

### 2026-08-21 - Goal for the imidazole-series dry 2D membranes

`goal_20260821_0.md` defines the formal build of corrected heteroaromatic
systems181, 271, and 361. The work is gated in two ordered stages: first create
new chemistry packages with strict RESP, CRU-neighborhood typing, native
GROMACS parameter provenance, graph-driven impropers, and complete
RTP/specbond audits; only packages passing those gates proceed to full membrane
construction.

Every formal membrane uses 10 chains, 150 CUs per chain, 120 bifunctional
crosslinkers, and 240 chloride ions. It must pass PolyConf/RTP consistency,
first-dry EM and 11 ns annealing, deterministic v5-balanced xy-only selection,
reaction/topology/Decimal-charge gates, the frozen InterMol/LAMMPS and xpoly
repair behavior, final pbc=xy GROMACS EM, complete geometry QC, and one-component
non-ion connectivity. All outputs are isolated under
`runs/imidazole_series_dry2d_20260821/`. The read-only
`dry2d-v1.0.0-20260820` baseline and all old chemistry runs remain untouched.

The existing CLI exposes membrane scale only in downstream commands.
`copolymer-input` remains chemistry-only; `dry2d-integrated` has `--chains`,
`--cus-per-chain`, and `--crosslinks`, but selects source packages through the
fixed names 181/271/361. That is unsafe for the new series because the labels
are reused for different chemistry. The new goal therefore requires a generic
package-driven dry2d entry point with explicit chain count, total CUs per
chain, and crosslink count. A normalized `target_system.json` must carry those
values through building, selection, reaction, topology, neutralization,
cleanup, and QC. The new interface avoids ambiguous `--dp`; if that legacy
alias is retained, its CU-versus-CRU meaning must be explicit and audited.

The intended user contract is therefore a two-layer CLI. `copolymer-input`
accepts CRU/CU SMILES, branch/linker chemistry, caps, and charge constraints
and creates a reusable chemistry package. A general package-driven dry2d
command then accepts `--chains`, `--cus-per-chain`, and `--crosslinks` for a
specific simulation target. `--cus-per-chain` is the degree of polymerization
measured explicitly in CUs. `--crosslinks` is an absolute number of
bifunctional linker molecules, not an intrinsically defined crosslinking
percentage; each such linker consumes two eligible branch sites. Any future
`--crosslink-fraction` option must state its denominator and be mutually
exclusive with `--crosslinks`.

For the 2026-08-21 goal run, the launch instruction should point to
`goal_20260821_0.md` as the authoritative contract, require the chemistry and
formal membrane stages in order, explicitly include the new package-driven
`--chains/--cus-per-chain/--crosslinks` interface, protect the frozen v1.0.0
baseline, and permit completion only after all three imidazole-series systems
pass the formal gates (or a genuine blocker is fully audited).

### 2026-08-21 - Imidazole-series Foyer coverage and ORCA runtime audit

The corrected 181/271/361 chemistry exposed a limitation in the SMARTS
recognition layer distributed with Foyer's OPLS-AA XML. This is not equivalent
to proving that GROMACS OPLS-AA lacks every corresponding atom type or bonded
parameter. In particular, the GROMACS force field already contains the native
imidazole atom-type rows `opls_557` through `opls_565`, while the Foyer XML
does not provide usable definitions for all required imidazole contexts.

The package-local Foyer XML is now augmented with audited definitions and
precedence rules for imidazole, N-substituted five-membered rings, the
N-adjacent vinyl backbone, the linker acetal center, and sulfonate. All three
systems complete CRU-neighborhood typing with `missing_types=0`. Exact native
GROMACS type names are projected downstream. The sulfonate assignment remains
explicitly classified as
`native_gromacs_parameter/chemical_analog_smarts_assignment`; successful
recognition must not conceal the fact that a chemical-analogy decision was
made. A terminal-context Foyer alias is normalized back to native
`opls_557` and audited as a context assignment rather than a new force-field
parameter.

RESP model generation was also made deterministic by deriving the RDKit
embedding seed from the chemical equivalence key rather than CU index. The
branch equivalence key now includes crosslinker identity. Consequently the
four unique RESP models for 181, 271, and 361 have byte-identical ORCA inputs
and starting coordinates and may reuse a completed output only after exact
input/coordinate SHA256 matching and strict normal-termination,
optimization, frequency, and RESP-table gates.

The first parallel ORCA attempt did not perform quantum chemistry because
`mpirun` was absent from `PATH`; ORCA stopped in its Startup module even
though the outer process returned zero. The executor now fails before
submission when more than one ORCA process is requested without `mpirun` and
records the resolved launcher. On this machine the verified runtime is
`module load OpenMPI/4.1.6-GCC-13.2.0`; a two-rank H2 ORCA 6.1.1 smoke test
terminated normally before restarting the four formal system181 RESP jobs.
The active tests pass (`58 passed`) and the frozen
`dry2d-v1.0.0-20260820` baseline still verifies byte-for-byte.

### 2026-08-21 - Separate typing coverage, parameter provenance, and frequency gates

The imidazole-series failure should be described narrowly as incomplete
chemical-environment coverage in the SMARTS/type definitions distributed in
the current Foyer OPLS-AA XML. It is not a fundamental inability of Foyer's
matching engine, and it does not by itself establish that the corresponding
GROMACS OPLS-AA parameters are absent. The workflow therefore keeps three
independent gates: Foyer chemical-environment recognition, exact Foyer type to
GROMACS nonbonded-row mapping, and native GROMACS bonded-class parameter
completeness.

All 31 atom types active in the corrected 181/271/361 packages have exact,
identical rows in the installed GROMACS 2024.4 `oplsaa.ff` files. Automatic
system181-specific bonded supplements were removed from the generalized
force-field generator. The new policy is `native_gromacs_parameters_only`:
generated angle/improper quartets may select a native GROMACS parameter, but
no guessed bonded row is silently appended. Any genuinely absent interaction
must remain visible at the topology/completeness gate.

Three ordinary CU/state ORCA calculations have now passed optimization,
frequency, RESP-table, and normal-termination checks. Their parsed frequency
sets contain no negative modes. The 99-atom crosslinked model optimized in 25
cycles; an eight-rank COSX/LEANSCF run then failed, while a four-rank retry is
stable in the analytical-frequency CP-SCF stage. CU/state RESP acceptance now
parses every ORCA frequency and rejects significant imaginary modes below
`-20 cm^-1`, instead of treating the presence of a frequency-section heading
as sufficient evidence. The active test suite now passes `60` tests and the
frozen `dry2d-v1.0.0-20260820` baseline remains byte-for-byte valid.

The distinction between Foyer recognition and parameter suitability became
important for the corrected charged rings. Native GROMACS describes
`opls_557` through `opls_565` as *imidazole* types, not as a validated
dialkylimidazolium parameter set. The current SMARTS overlay can make Foyer
match the positively charged `[n+]` ring, but mapping that ring onto the
neutral-imidazole rows is a chemical analogy. `missing_types=0` therefore does
not make this assignment production-ready.

The typing-model provenance now records formal atomic charge and membership in
a positively charged aromatic ring. A dedicated
`cu_state_chemical_analog_assignment_audit.json` reports every affected atom.
The current counts are 88 assignments for system181, 92 for system271, and 96
for system361; these totals include both imidazolium-ring and sulfonate
analogies. The audit cites the native GROMACS atom-type table, the CL&P
dialkylimidazolium force field (`10.1021/jp0362133`), and the GROMACS-adapted
OPLS-2009IL revision (`10.1021/acs.jctc.7b00520`). Those publications confirm
that imidazolium ionic liquids required dedicated or critically re-evaluated
terms in an OPLS-derived framework. RESP charges do not by themselves validate
the neutral-imidazole Lennard-Jones and bonded terms for this ionic state.

The generic dry2d CLI also now forwards `--reuse-equivalent-from` correctly,
uses exact rather than substring atom-type row matching, and supports stable
counterion-placement seeds for nonnumeric system labels. Counterion audit text
uses the actual target contract instead of a hard-coded `120 -> 240` statement.
The active suite passes `64` tests; the frozen baseline remains unchanged.

### 2026-08-21 - RESP reuse correction and ionic parameter-source gate

All four unique system181 CU/state RESP jobs now pass strict normal
termination, optimization, frequency, and RESP gates. The 99-atom crosslinked
model has 297 parsed frequencies; its minimum is `-6.65 cm-1`, with no mode
below the significant-imaginary threshold of `-20 cm-1`. The retained
crosslinked fragment charge is constrained to and recovers `+2.000 e`.

System271 and system361 reuse the same four quantum-chemistry results because
their CU/state chemical-equivalence keys match. The reuse audit was corrected
after observing that ORCA overwrites the working `.xyz` with optimized
coordinates. Reuse now compares an immutable graph signature containing atom
order, bonding, and initial geometry, while ignoring package-position labels
such as `CU1` versus `CU2`; it separately compares the normalized ORCA
chemistry protocol while treating `%pal nprocs` as a resource setting. Raw
working-file hashes remain visible but are not misused as the chemistry gate.
Both target packages reused all four outputs and produced complete projected
RESP tables (`365` rows for 271 and `371` for 361, with zero uncovered atoms).

The three RTP drafts and GROMACS probe packages are now generated. Each uses
31 exact native GROMACS atom-type rows, has zero missing RESP charges, zero
missing atom types, and zero unresolved graph-driven impropers. This does not
release formal membrane construction because parameter suitability is a
separate gate.

Native GROMACS documents `opls_557`-`opls_565` for neutral imidazole. It also
documents `opls_474`/`opls_475` for sulfonamide `S(=O)2(OR)`, not tethered
alkylsulfonate `R-SO3-`. Therefore the current SMARTS assignments for both the
positively charged imidazolium rings and sulfonate groups remain explicit
chemical analogies. A directly relevant production parameter source is the
CL&P OPLS-derived extension for trialkylimidazolium and alkylsulfonate
(`10.1021/jp800281e`), which reports condensed-phase validation. Its complete
tables must be translated into a separate provenance-audited parameter layer
before the 11 ns formal membrane builds are released; adding SMARTS alone is
not sufficient.

### 2026-08-21 - Subsequent implementation of the ionic parameter layer

The parameter-layer task above is now implemented. Foyer remains the first
atom-identity matcher, but graph-proven positive dialkylimidazolium and
alkylsulfonate states are remapped to five distinct xpoly CL&P GROMACS atom
types/classes. Neutral imidazole is deliberately left on native OPLS-AA. The
generated layer contains source-audited nonbonded, bond, angle, and OPLS
Fourier-to-Ryckaert-Bellemans torsion rows from the `jp800281e` SI (verified MD5
`90416dc8e580172f043cc2335e6431ac`), while retaining xpoly RESP charges.

All 181/271/361 chemical packages now have zero missing atom types and zero
remaining chemical-analogy assignments. The full Python suite passes 69 tests
and the frozen dry2d-v1.0.0 baseline still verifies. This resolves the limited
Foyer-SMARTS/native-OPLS coverage issue at package level, but it does not yet
release production structures: an actual CU-state `pdb2gmx/grompp` probe must
still pass with zero missing bonded parameters and exact special-bond/improper
audits.

The first independent `2 chains x 20 CUs x 1 crosslink` topology smoke test
then exposed a separate generalization defect before reaching `pdb2gmx`: the
selector applied the formal 10-chain targets (`chain_pair_coverage >= 40` and
`min_partner_degree >= 7`) literally to every requested system size. Selector
acceptance now uses auditable feasible targets
`min(40, available chain pairs, crosslinks)` and
`min(7, chains-1, endpoints per chain)`. The original formal preview booleans
are retained, and the 10-chain/120-link production target still requires
exactly 40 and 7; only genuinely smaller smoke systems receive scaled gates.

### 2026-08-21 - Real topology smoke separates typing from parameter coverage

The user correctly identified limited Foyer chemical-environment coverage as
one source of the imidazole-series difficulty. The real runtime result adds an
important distinction: Foyer assigns atom identities, but does not generate
or validate every GROMACS bonded parameter implied by those identities.

A `2 chains x 20 CUs x 1 crosslink` system181 smoke test now reaches the real
topology gate. `pdb2gmx` succeeds, both expected special bonds are present,
and the topology contains exactly all `170` expected impropers. The raw charge
is `+2.000 e`, consistent with one crosslinker before adding two chloride
counterions. `grompp` nevertheless reports `162` missing bonded interactions
covering `17` unique bonded-class tuples. The new generic audit resolves all
of them to atoms, residues, and context: `138` are neutral-polymer backbone
torsions, `12` are crosslinker-internal, and `12` are special-bond-interface
terms. A counter bug that formerly double-counted plural `types` messages was
fixed and regression-tested; the current suite passes `71` tests.

The primary paper and SI for atomistic polymerized
1-butyl-3-vinylimidazolium PF6 (DOI `10.1039/C7CP05489K`) were recovered and
audited locally. Its SI supplies polymer-specific backbone atom classes and
complete bonded tables, supporting the conclusion that polymerization creates
environments requiring dedicated parameters. Because that system is a
positively charged polymeric ionic liquid, its terms cannot be silently reused
for the neutral N-vinylimidazole CUs in 181/271/361. Exact literature mapping
or targeted QM bonded-parameter derivation is required; analogy-only rows must
remain visible blockers.

### 2026-08-21 - Foyer coverage versus complete force-field coverage

The current difficulty can be described partly as limited Foyer chemical-
environment coverage, but that statement alone is incomplete. Foyer is used
by xpoly to assign atom identities. A successful Foyer assignment does not
prove that the native GROMACS OPLS-AA bonded tables contain every bond, angle,
proper torsion, and improper needed after polymerization and crosslinking.

The real system181 topology smoke makes the distinction measurable. Its `162`
missing occurrences initially appear as `17` directional type tuples; reverse-
equivalent interactions reduce these to `11` canonical requirements: one
neutral-polymer `CT-CT` torsion class, five `CO-CT` torsion classes, two
`CO-OH` torsion classes, two `XINA-CT` interface torsion classes, and one
`XINA-CT-CO` interface angle. Thus atom typing, exact GROMACS atom-type row
mapping, and bonded-parameter completeness are separate gates.

The endpoint carbon assigned native `opls_908` was checked rather than rejected
from its textual description alone. Its GROMACS bonded class is `CT` and its
Lennard-Jones values match the generic CL&P side-chain `CT` used by the primary
ionic parameter source. The present evidence therefore does not show that its
nonbonded numerical identity is wrong; the unresolved problem is the absence
of the new bonded combinations around the post-reaction interface.

An exact search of the installed Foyer OPLS-AA XML found only one of the 11
canonical tuples (`HC-CT-CO-HC`, equivalent by reversal to the runtime tuple)
that is absent from native GROMACS `ffbonded.itp`. Because that XML torsion row
does not itself carry an explicit primary-source citation, it remains a
candidate requiring provenance review, not a silently accepted production
parameter. The neutral-poly(vinylimidazole) AMBER paper by Flebbe et al.
(DOI `10.1002/(SICI)1521-3919(19981101)7:6<567::AID-MATS567>3.0.CO;2-N`)
supports state-specific parameterization but is not an exact OPLS parameter
source. The remaining gate is exact literature mapping or targeted, audited QM
parameterization, followed by a real `grompp` test with `missing_params=0`.

The distinction is now enforced by two reusable audit modules rather than only
documented manually. `bonded_parameter_resolution.py` compares every canonical
runtime requirement against exact native GROMACS rows, exact CL&P extension
rows, and exact Foyer XML rows. For system181 it reports `0` native/CL&P exact
matches, one Foyer-XML-only candidate with incomplete per-row provenance, and
ten requirements for targeted QM treatment. The full test suite passes `76`
tests after adding reverse-order canonicalization and source-classification
regressions.

The QM workload was reduced without changing the target environments. The
existing 21-atom neutral CU1 model covers the missing `HC-CT-CT-NA` backbone
torsion. A new 30-atom, net-`+1` endpoint model represents one half of the
crosslinked product as polymer-like tertiary-C-capped imidazolium linked to
`CH2-CH(OH)-OCH3`. A methyl cap on the other imidazolium N was explicitly
rejected because it fell outside the real branch-state Foyer environment. The
corrected reduced model passes Foyer typing and graph matching and contains all
one missing interface-angle class and nine missing interface/linker torsion
classes. Two such chemically equivalent endpoints make the full `+2`
crosslinked residue; the reduced model charge is therefore intentionally `+1`.

The endpoint ORCA optimization/frequency input uses the established
`B3LYP/6-311G(d,p)`, SMD water, TightSCF protocol with eight processes. ORCA
6.1 requires its absolute executable path and the host
`OpenMPI/4.1.6-GCC-13.2.0` module. Its PMIx/UCX communication sockets are
blocked inside the filesystem sandbox, so the audited parallel job must run
outside that sandbox, as did the earlier RESP calculations.

### 2026-08-21 - Crosslinker graph discrepancy behind the CO parameter gap

A read-only comparison against `20260702/10Q5.ff/2C5.rtp` found that the
current goal crosslinker and the historical glycidyl-ether reaction product
are not the same graph. The goal input
`[*:1]CC(O)O...OC(O)C[*:2]` places an ether oxygen directly after each
OH-bearing carbon, creating a two-oxygen acetal-like `CO` class. The historical
2C5 bonded path is `N-CH2-CH(OH)-CH2-O-...-O-CH2-CH(OH)-CH2-N`, whose linker
body is represented by
`[*:1]CC(O)COCCOCCOCCOCCOCC(O)C[*:2]`.

The difference is not merely notation. Excluding dummy ports, the current
input contains 16 C and 9 O, whereas the 2C5-derived body contains 14 C and
7 O. Most of the runtime `CO-CT` and `CO-OH` gaps are therefore associated
with chemistry absent from the historical product. Limited force-field
coverage remains a valid concept, but it must not be used to parameterize away
a possible input-formula error.

The endpoint model for the literal goal input completed B3LYP/6-311G(d,p)
Opt/Freq normally, converged, and had 90 reported frequencies with no negative
mode. Its three relaxed scans were then stopped and preserved when the graph
discrepancy was identified. The neutral-polymer `HC-CT-CT-NA` scan is
crosslinker-independent and continues. Formal release now requires an explicit
choice between the literal goal chemistry plus bespoke `CO` parameters and the
historical glycidyl-ether product plus complete regeneration of the
crosslinked chemistry package.

A nonproduction chemistry/typing probe was then run for the 2C5-derived
candidate in a separate comparison directory. All eight branch-neighborhood
contexts passed Foyer, 694 projected atoms were typed with zero missing types,
and the crosslinker contained no `opls_193`/`CO` atoms. Its endpoint sequence
uses native `CT-CT(OH)-CT-OS` identities instead. This establishes that the
current `CO` gap follows from the literal input graph rather than an inherent
inability of Foyer to recognize the glycidyl-ether opening product. RESP and a
real corrected topology were deliberately not claimed by this graph-only
probe.

The resulting interpretation is deliberately layered. Limited Foyer coverage
can cause an atom-typing failure, but it is only one possible cause. Before
extending atom definitions or fitting parameters, xpoly must first verify that
the input molecular graph represents the intended post-reaction product. A
successful Foyer assignment then establishes atom identities only; it does not
establish that native GROMACS OPLS-AA contains every required bond, angle,
proper, and improper parameter. These three gates -- chemistry graph, atom
typing, and bonded-parameter completeness -- must remain separately audited.

The crosslinker-independent neutral-backbone relaxed scan subsequently
completed in ORCA 6.1.1. All 12 `HC-CT-CT-NA` constrained optimization points
converged and ORCA terminated normally after about 58 minutes. The parser
accepted 12 final energies and found a relative QM range of 0.00--22.98
kJ/mol. This is retained as a fit target only; no OPLS/RB coefficients are
released until the fit diagnostics and real-topology validation pass. The
crosslink-endpoint scans were paused pending authoritative selection of the
literal goal graph or the historical 2C5 glycidyl-ether graph.

The authoritative `goal_20260821_0.md` was then reread. Its Exact Chemistry
Inputs explicitly select the literal `[*]CC(O)O...OC(O)C[*]` graph, so the
formal run must retain that graph even though it differs from historical 2C5.
The three endpoint torsion scans and one endpoint angle scan were restarted in
a new non-overwriting directory, each with eight ORCA processes pinned to a
separate eight-logical-CPU set.

The fitting path was also tightened. Raw QM energies will not be fitted
directly to an isolated Fourier expression because the scans contain
nonbonded, angle, and other torsional contributions. Candidate missing bonded
terms must instead reproduce equivalent constrained QM/MM profiles while
retaining OPLS nonbonded terms. Q-Force 0.6.14, which implements published
QM-based molecule-specific bonded augmentation (DOI
`10.1021/acs.jctc.1c00195`), is being evaluated as an independent candidate
generator. Its output remains subject to exact-class projection, provenance,
fit diagnostics, real `grompp`, and final geometry validation.

Q-Force 0.6.14 was installed in the isolated `.conda_xpoly` environment. Its
upstream `pkg_resources` import is incompatible with setuptools 83, so the
environment was explicitly pinned to setuptools 80.9.0 rather than patching
third-party source. A new `bonded_qforce_audit.py` gate verifies the versions,
the +1 singlet/8-process ORCA input, OPLS combination and 1-4 scaling rules,
and exact atom-by-atom agreement between Foyer/xpoly projected types and the
Q-Force external-LJ list. The 30-atom endpoint probe passes all checks and all
18 unique external atom types exist in the generated GROMACS
`ffnonbonded.itp`. This accepts only the setup, not any fitted parameter.

The relaxed-scan parser was also strengthened. Production acceptance now
requires the declared number of points, sequential step numbers, unique target
coordinates, a consistent scanned atom tuple, the expected coordinate kind,
an energy and converged optimization for every point, and normal ORCA
termination. The completed neutral scan passes the strict 12-point dihedral
gate. The active test suite now has 81 passing tests and the frozen
`dry2d-v1.0.0-20260820` baseline verification remains PASS.

The present blocker was clarified once more as two separate coverage layers.
Foyer's built-in SMARTS library does not by itself cover every ionic-imidazole
environment in systems 181/271/361; the audited CL&P-derived atom-type
extension is therefore necessary. After that extension, however, the literal
crosslink endpoint model is fully typed by Foyer: there are no untyped atoms.
The remaining failure occurs later, after exact projection from Foyer atom
types to GROMACS atom-type rows and bonded classes. Native GROMACS OPLS-AA
does not contain every angle and torsion class tuple required by the literal
`N+-CH2-CH(OH)-O-...` endpoint. Thus it is inaccurate to describe the current
blocker simply as limited Foyer chemical-environment support. Foyer coverage
caused the earlier atom-typing gap; GROMACS bonded-parameter coverage is the
active gap. Both are real, but they require different remedies and separate
audit gates.

At this checkpoint the four literal-endpoint ORCA relaxed scans remain active
on four disjoint eight-CPU sets. The observed completed scan-step counts were
8/13 for the `XINA-CT-CO` angle, 5/12 for the `XINA-CT` torsion, 4/12 for the
`CT-CO` torsion, and 4/12 for the `CO-OH` torsion. No parameter has been
accepted from these incomplete profiles.

The original `CO-OH` scan then stopped during its fourth reported point due
to a segmentation fault in ORCA 6.1.1's SHARK/COSX MPI worker, not because a
completed geometry point failed the optimization criterion. The first three
converged points and the complete failing output were preserved. A separate,
non-overwriting continuation starts from the third optimized geometry and
computes the remaining 147.282174--387.282174 degree grid on logical CPUs
16--23.

A general `bonded_scan_stitch.py` recovery gate was added for this situation.
It accepts a segmented scan only when every expected target is represented by
exactly one converged energy, no unexpected completed target is present, the
coordinate kind and scanned atoms remain consistent, and at least one segment
terminates normally. Abnormal source segments remain visible in the audit as
recovered evidence. Missing or duplicate points fail the gate. The active test
suite now has 83 passing tests, including interrupted-scan recovery tests, and
the frozen `dry2d-v1.0.0-20260820` baseline verification remains PASS.

The shared `/scratch/shared` mount later disappeared because of a host power
outage. This externally interrupted all four active ORCA scan processes and
the first `CO-OH` continuation; it is not classified as a chemistry,
optimization-convergence, or force-field failure. The mount was restored by
the user. Complete converged points and their coordinates survived: 8/13 for
the angle, 4/12 for each `XINA-CT` and `CT-CO` torsion, and 3/12 for the
original `CO-OH` torsion. Four new non-overwriting continuations were started
from those last converged geometries on disjoint CPU sets 0--7, 8--15, 16--23,
and 24--31. A companion `audit_stitched_scans.sh` will apply the strict
segmented-scan gate and emit individual JSON/CSV evidence plus a four-scan
collection audit after the continuations finish.

The limited stock OPLS-AA coverage observed here motivates a future GAFF2
backend. The ionic site is more precisely an imidazolium environment rather
than a conventional aliphatic quaternary ammonium center. CL&P supplies an
OPLS-derived ionic-liquid extension for the ring itself, while the reacted
`N+-CH2-CH(OH)-O-...` interface still needs explicitly sourced bonded terms.
GAFF2/Antechamber is therefore a sensible broader-coverage alternative, but
it must remain subject to the same atom-typing, missing-parameter, improper,
inter-residue, conversion, and provenance gates. The intended architecture is
to keep chemistry construction, ORCA/RESP, residue/specbond generation, and
geometry cleanup force-field-independent, with selectable `oplsaa-clp` and
`gaff2` parameter backends. The active goal will not switch force fields in
mid-run: it continues with OPLS-AA + CL&P plus clearly classified QM-derived
bonded augmentation, providing a traceable benchmark for later GAFF2
comparison.

A separate neutral-backbone Q-Force probe was prepared for the remaining
`HC-CT-CT-NA` requirement. The existing 21-atom CU1 RESP model passed Foyer
for every atom and every Foyer type maps to an exact GROMACS atom-type row.
Its previously completed B3LYP/6-311G(d,p) SMD(water) Opt/Freq Hessian,
optimized coordinates, and Mayer bond-order output are reused byte-for-byte.
The Q-Force nonbonded charges are the same existing ORCA RESP values, bridged
into `ext_q` without renormalizing any atom. Their sum is
`-1.0000000002e-6 e`, accepted under an explicit `2e-6 e` tolerance reflecting
the six-decimal source precision. The generalized Q-Force audit now supports
both ORCA `* xyz` and `* xyzfile` syntax, configurable target charge/local
filenames, and mandatory external-charge/charge-bridge checks. The complete
neutral probe setup passes every gate; no fitted parameter has yet been
accepted.

The meaning and before/after behavior of `inplane_ratio` were examined. The
implemented metric centers all non-CL polymer x/y coordinates, forms their 2D
covariance matrix, and reports the larger principal eigenvalue divided by the
smaller. A value of 1 is isotropic; cycle 4 gives 1.04471, meaning 4.47% unequal
principal variances, or only about 2.21% unequal RMS extents after taking the
square root. The 1.04 gate corresponds to about 1.98% unequal RMS extents. A
coordinate-imaging check found only seven xy-outside atoms and changed the
ratio only from about 1.04440 to 1.04455 after wrapping, so the narrow failure
is not a periodic-image artifact.

Annealing did not improve every uniformity metric monotonically because the
adaptive search selected quenched potential energy, not uniformity, as agreed.
The clearest improvements from the old formal endpoint to the selected cycle-4
minimum were xl_xy5_cv 0.44488->0.33333 (-25.1%), xl_z10_cv
0.30046->0.17078 (-43.2%), xl_xy8_cv 0.64291->0.57735 (-10.2%), chain
orientation nematic 0.32094->0.17787 (-44.6%), and the aggregate score
6.40732->6.23422 (-2.7%). Conversely, inplane_ratio worsened
1.01621->1.04471, thickness_cv worsened 0.02086->0.03108 while remaining
inside its gate, and polymer xy density CVs also increased. Crosslink count,
endpoint quota, chain-pair coverage, partner degree, and pair maximum are
topological selector properties and therefore were unchanged by coordinate
annealing. The scientifically accurate conclusion is targeted improvement of
crosslink spatial distribution, not broad improvement of all uniformity
metrics.

Additional thickness and polymer-density statistics clarify the apparent CV
changes. Across the 25 local 5x5 xy thickness bins, mean robust thickness
changed from 13.0876 to 12.99025 nm, standard deviation from 0.27297 to 0.40372
nm, thickness_cv from 0.02086 to 0.03108 (+49.0% relative, +0.01022 absolute),
and the local min/max range from 12.5210--13.7608 to
12.1448--13.6872 nm. The thickness range widened from 1.2398 to 1.5424 nm, but
the final CV remains below the 0.035 hard limit.

For polymer xy atom density, the 5x5 grid mean remained 1284.8 atoms per bin
while its standard deviation increased from 41.03 to 45.22 atoms, giving
poly_xy5_cv 0.03193->0.03519 (+10.2%). The 8x8 grid mean remained 501.875 atoms
per bin while its standard deviation increased from 21.72 to 28.68 atoms,
giving poly_xy8_cv 0.04329->0.05715 (+32.0%). These are small absolute CVs and
are score terms rather than current hard gates. They show a modest loss of
polymer-density uniformity, especially at the finer spatial scale, even though
crosslink-center xy and z uniformity improved substantially.

After the neutral Q-Force type projection, RESP charge bridge, generalized
input audit, and scan-stitch recovery additions, the complete active test
suite has 87 passing tests. The frozen `dry2d-v1.0.0-20260820` baseline was
verified again and remains PASS.

CL&P was clarified as the Canongia Lopes--Padua all-atom force-field family
for ionic liquids, not an executable simulation program. It is a fixed-charge,
nonpolarizable parameter system developed in the spirit of OPLS-AA, with
atom identities, charges, Lennard-Jones terms, and bonded parameters intended
to be internally consistent and transferable among supported ion families.
GROMACS or LAMMPS still performs the actual simulation; the CL&P repository
provides parameter databases that can be translated to those engines. In
xpoly, Foyer first recognizes the molecular environment, selected ionic atoms
are remapped to audited CL&P-derived types/classes (`XINA`, `XICR`, `XICW`,
`XSO`, and `XOS3`), and the resulting rows are written into the GROMACS force
field. The 2008 source (DOI `10.1021/jp800281e`) covers relevant imidazolium
and alkylsulfonate/alkylsulfate families, but does not automatically cover the
new reacted `imidazolium-N+-CH2-CH(OH)-O-polyether` bonded interface. Those
remaining exact class tuples still require explicit QM-derived augmentation.
CL&Pol, the later polarizable model, is distinct and is not being used in the
current fixed-charge workflow.

Keeping this CL&P layer is preferable to forcing the ionic atoms into ordinary
stock OPLS-AA identities: the chemical interpretation is more appropriate,
the source is citable, and audits can distinguish native GROMACS OPLS-AA,
CL&P extension, and newly fitted QM terms. Just as importantly, the explicit
layer reveals rather than hides its boundary at the post-reaction interface.

For a future ChatGPT-assisted literature search, the query should explicitly
separate four categories: CL&P-only simulations; statements that CL&P was
developed in the spirit of OPLS-AA; genuine mixed OPLS-AA/CL&P topologies;
and systems with a covalent OPLS-AA/CL&P interface. Requested evidence should
include the exact fragment assignment, cross-interface bonds/angles/proper and
improper terms, LJ mixing and 1-4 scaling, charge scaling or refitting,
simulation engine, available inputs, validation data, citation, and DOI. The
target chemistry should be stated as an OPLS-AA crosslinked polymer with
covalently attached imidazolium/sulfonate functionality, chloride
counterions, and an `imidazolium-N+-CH2-CH(OH)-O-polyether` reacted interface.
This wording guards against treating shared OPLS-like functional forms as
proof that a published covalent mixed-force-field topology already exists.

The Q-Force candidate setup was corrected to disable Urey--Bradley terms.
Those extra 1--3 terms are not part of the target OPLS-AA bonded functional
form; leaving Q-Force's default enabled could transfer part of the fitted angle
stiffness into a term that xpoly would not install. `bonded_qforce_audit.py`
now enforces `urey = no`. The 30-atom endpoint setup remains accepted after
this stricter OPLS functional-form check.

### 2026-08-21: Audited Q-Force scan reuse and constrained fitting

An accepted 12-point ORCA relaxed scan of the neutral backbone model was
bridged into Q-Force fragment order without recalculating coordinates or
energies. The bridge requires an accepted source scan audit, a bijective
element/geometry atom mapping, the exact central bond, the expected
`HC CT CT NA` source quartet, 12 coordinate frames, 12 energies, finite data,
and a parser-compatible charge file. The bridge passed all of these gates.

The first ordinary Q-Force fit was deliberately not accepted as a production
parameter. It refitted more than the missing bonded class and therefore mixed
the new term with terms that should remain native GROMACS OPLS-AA. Its profile
statistics were useful as diagnostics (`R2 = 0.9446`, RMSE `1.54 kJ/mol`,
maximum absolute residual `3.90 kJ/mol`), but its coefficients cannot be
installed while retaining native OPLS terms unchanged.

A constrained Q-Force adapter was therefore added. It reads GROMACS RB rows,
resolves exact and wildcard patterns, fixes every non-target flexible term to
its selected native GROMACS coefficient, and permits only the requested
missing bonded class to vary. Further inspection showed that stock Q-Force
selects only representative end atoms for each flexible central bond, whereas
GROMACS topology generation can contain additional H-ended proper quartets.
Consequently the adapter now expands all neighbor quartets around Q-Force
flexible central bonds, collapses equivalent terms by GROMACS bonded class,
fixes all native classes, and fits the shared missing `HC CT CT NA` class.
This avoids fitting a heavy-atom representative and incorrectly presenting it
as the missing H-ended GROMACS parameter. The original unconstrained Q-Force
candidate remains preserved for audit and is not overwritten.

The new scan bridge and constrained-RB resolver tests pass, and the complete
active suite now reports `88 passed`. The frozen
`dry2d-v1.0.0-20260820` baseline verification still passes unchanged.

### 2026-08-21: Asking ChatGPT about combined OPLS-AA and CL&P use

The literature question should not merely ask whether OPLS-AA and CL&P are
"compatible." It must distinguish CL&P-only work, descriptions of CL&P as an
OPLS-derived force field, noncovalent mixed OPLS-AA/CL&P systems, and systems
containing a true covalent boundary between OPLS-AA and CL&P fragments. The
requested evidence should include the modeled system, exact atom/fragment
assignment, source of cross-boundary bonds, angles, proper and improper
dihedrals, Lennard-Jones mixing and 1-4 scaling, charge treatment, software,
available topology/input files, validation, and DOI. For the current xpoly
case, the query should explicitly mention the reacted
`imidazolium-N+-CH2-CH(OH)-O-polyether` interface, sulfonate functionality, and
chloride counterions. This prevents a paper that only uses the OPLS-like CL&P
functional form from being misreported as evidence for an explicitly mixed,
covalently connected OPLS-AA/CL&P topology.

### 2026-08-21: Endpoint QM scans and constrained bonded-parameter evidence

The interrupted endpoint QM calculations were recovered without silently
discarding their completed segments. Four stitched relaxed scans passed their
source, frame-count, atom-order, geometry, and energy audits: the `XINA-CT-CO`
angle has 13 points, and the `XINA-CT`, `CT-CO`, and `CO-OH` torsions each have
12 points. The endpoint ORCA charge/bond-order calculation also terminated
normally and contains Mayer bond orders and CHELPG data.

The three endpoint torsion scans were mapped bijectively into their exact
Q-Force fragment atom orders. The constrained fitting model keeps native
GROMACS RB classes fixed, fits one representative missing class for each new
central-bond interface, and fixes other unresolved same-center supporting
classes to zero with an explicit audit. A zero supporting term is not labeled
as a native OPLS parameter. The representative fitted classes are
`CO CT XINA XICR`, `OS CO CT XINA`, and `CT CO OH HO`. The endpoint fit is
still running and no resulting coefficient is eligible for installation until
all profile diagnostics pass.

The accepted 13-point relaxed angle scan gives a minimum at about 112.08
degrees. A harmonic fit gives an equilibrium angle of 112.744 degrees and a
force constant of 734.370 kJ mol-1 rad-2, with R2 = 0.9943, RMSE = 0.666
kJ/mol, and a maximum residual of 1.219 kJ/mol. The independent Q-Force
Hessian estimate (112.076 degrees and 378.030 kJ mol-1 rad-2) is retained as a
comparison candidate; the accepted relaxed-scan fit is the selected angle
evidence at this stage.

The ten-cycle low-ridge recheck of the neutral `HC CT CT NA` constrained fit
did not pass. Its R2 is 0.8562, RMSE is 2.484 kJ/mol, and maximum residual is
5.050 kJ/mol. Increasing the number of Q-Force optimization cycles therefore
did not repair the single-class model. These coefficients must not be
installed, and the R2 gate must not be lowered to hide the failure. The active
test suite reports 92 passed, and the frozen `dry2d-v1.0.0-20260820` baseline
still passes.

### 2026-08-21: Published mixed OPLS-AA/CL&P polymer evidence

A source-verified example was identified in Wang et al., *Nature
Communications* 16, 1099 (2025), DOI
`10.1038/s41467-024-55621-z`, on a quaternized polynorbornene anion-exchange
membrane. The paper states that bromide and quaternary-ammonium parameters were
taken from CL&P and the remaining all-atom interactions were handled in the
OPLS-AA framework. Its open supporting information provides explicit
nonbonded, bond, angle, and torsion tables and reports 0.8 scaling of ionic
charges. It also compares simulated swelling and ionic conductivity with
experiment.

The supporting table contains an `H*-C*-C*-N` Fourier torsion with coefficients
`(-1.013, -0.709, 0.473, 0.000) kcal/mol`. This is useful proof that an
auditable OPLS-AA/CL&P polymer combination and a cross-environment bonded table
have been published. It is not automatically transferable to xpoly: the
published nitrogen is in a quaternary-ammonium environment, whereas the
current missing class terminates at an imidazole/imidazolium-related nitrogen,
and the published model scales ionic charges while the current constrained
RESP model preserves the requested +2 product charge. The literature value is
therefore a comparison candidate, not an installed parameter.

### 2026-08-21: Reusable ChatGPT query for OPLS-AA/CL&P evidence

The source-verification request for combined OPLS-AA and CL&P studies was
saved separately as `oplsaa_clp_chatgpt_query_20260821.md` at the repository
root. It includes strict English and Chinese prompts, a shorter prompt, and
criteria for distinguishing CL&P-only models, merely OPLS-like models,
noncovalent OPLS-AA/CL&P mixtures, and genuine covalent mixed topologies.
The query also requires bonded-interface provenance, charge treatment,
combination and 1-4 rules, public topology evidence, and validation data.

### 2026-08-21: Official CL&P PVEmIm parameter evidence

The official DLPGEN CL&P library and its 51-unit
poly(1-vinyl-3-ethylimidazolium) example were audited. The library explicitly
contains polymer-specific `C1i`/`H1i` types and the bonded class
`HC CT CT NA` with a zero Fourier torsion. This is an exact class match to the
138 dominant missing occurrences in the system181 topology and is strong
evidence from a covalent poly(vinyl imidazolium) model. It is not yet treated
as an exact chemical-state match because those system181 occurrences are in
neutral N-vinylimidazole CUs, while the DLPGEN example is imidazolium.

The audit also found a source-version difference: the 2008 CL&P supporting
information gives `NA CT CT` an angle force constant of 488.3 kJ mol-1 rad-2,
whereas the current official DLPGEN library gives 418.0 at the same 112.7-degree
equilibrium angle. xpoly must therefore identify the precise CL&P source and
must not silently mix versions. The detailed evidence and hashes are recorded
in `comparison/literature/CLP_PVEMIM_PARAMETER_RELEVANCE.md` and its JSON audit.

### 2026-08-21: Junction-first OPLS-AA/CL&P policy

The user supplied a strict literature-search synthesis and required that xpoly
stop treating an OPLS-like functional form as sufficient evidence for direct
topology splicing. The agreed next gate is a complete local audit of the real
`imidazolium-N+-CH2-CH(OH)-O-polyether` reacted junction before final topology
generation. Ordinary remote polymer regions remain OPLS-AA; source-verified
remote imidazolium, alkylsulfonate, and chloride environments may use CL&P;
the new junction is handled interaction by interaction.

Every junction atom type, charge, bond, angle, proper, and improper must be
classified as native OPLS-AA, native CL&P, a documented chemically equivalent
analogue, QM fitted, or QM fitting required. Whole reacted-model constrained
RESP remains mandatory, and ionic charge scaling is not implicit. Combination
rules, `fudgeLJ`, `fudgeQQ`, LJ mixing, and junction-spanning 1-4 pairs must be
audited. The policy is recorded in
`comparison/JUNCTION_PARAMETERIZATION_POLICY.md`. Current endpoint Opt/Freq,
angle scan, and torsion scans are retained as evidence for this gate; they are
not permission to auto-fill an unverified parameter.

### 2026-08-21: Correction to the junction-first wording

The user clarified that the command-like instructions in the preceding
ChatGPT response were not intended as new xpoly task requirements. ChatGPT had
misread a request to help formulate a reply and expanded a literature summary
into commands. The user's actual intent is to contribute literature evidence
and discuss which parameterization strategy is most reasonable before deciding
on implementation.

Accordingly, `comparison/JUNCTION_PARAMETERIZATION_POLICY.md` is now labeled
as an experimental working proposal rather than a user-mandated gate. The
newly created `junction_parameter_audit.py` remains an experimental diagnostic
that reads a real pdb2gmx topology; it is not wired into the production CLI or
completion criteria. The original goal order is restored. Existing QM fits may
finish and remain evidence, but no new production-force-field decision follows
automatically from the mistaken command wording.

The corrected literature interpretation is that a covalently tethered
OPLS-AA/CL&P partition has a published precedent (Wang et al., 2025), while
the exact junction parameters remain non-transferable without local chemical
comparison. The Sappidi et al. ionene example supports a second legitimate
strategy: treat the covalently incorporated ionic polymer as a whole OPLS-like
polymer and derive charges for the complete polymer fragment, while reserving
CL&P for external ionic-liquid species. These precedents support discussion of
multiple strategies rather than prescribing one workflow.

The resulting technical preference, pending further discussion, is a
source-aware hybrid rather than either force-field rejection or mechanical
splicing. Remote neutral polymer/polyether atoms retain GROMACS OPLS-AA;
source-verified charged imidazolium and alkylsulfonate states may retain CL&P;
and the complete reacted `branch_A-linker-branch_B` model retains its +2
constrained RESP charges. The junction bonded path in the current topology is
`XINA-CT-CO-(OH/OS)`. CL&P directly covers the `XINA-CT` bond and ring-side
`XICR/XICW-XINA-CT` angles, while `XINA-CT-CO` and several proper torsions
remain the chemically new part requiring exact analogue review or QM evidence.

The current generated GROMACS defaults were verified as combination rule 3,
generated pairs enabled, `fudgeLJ=0.5`, and `fudgeQQ=0.5`. Uniform 0.8 charge
scaling is not adopted implicitly because it would define a different
electrostatic model from the requested integer-charge constrained RESP model.
A scaled-charge variant would need consistent cation/anion treatment and
separate property validation.

The Nature Communications 2025 case establishes feasibility of a covalently
tethered CL&P ionic group within an OPLS-AA polymer but does not establish
transferability to the present imidazolium epoxide-opening junction. CL&P V,
DOI `10.1021/jp9120468`, is the highest-priority analogue source to inspect in
detail because it treats hydroxy- and ether-functionalized imidazolium. The
Sappidi 2022 ionene work, DOI `10.1016/j.jil.2021.100013`, remains a legitimate
fallback precedent for treating the covalently incorporated ionic polymer as
a complete OPLS-like polymer with newly derived QM charges while using CL&P
only for external ionic-liquid species.

### 2026-08-21: Corrected literature evidence and CL&P V boundary

The user supplied a corrected, discussion-only version of the literature
summary. The command-like requests in the earlier ChatGPT text were accidental
and are explicitly ignored. The literature evidence changes the feasibility
assessment, but it does not itself authorize any production parameter.

The Wang et al. 2025 anion-exchange-membrane study is accepted as a genuine
precedent for a covalently tethered CL&P ionic region in an otherwise OPLS-AA
polymer topology. It establishes that such a partition is defensible in
principle. Its quaternary-ammonium junction is chemically different from the
current `imidazolium-N+-CH2-CH(OH)-O-polyether` junction, and the publicly
available information does not establish a directly transferable complete
cross-boundary bonded and charge model.

The current official CL&P repository was then inspected directly. Its
hydroxyethylimidazolium model has the local path
`imidazolium-NA-C1A-C2O-OH`, corresponding to
`imidazolium-N-CH2-CH2-OH`. The accompanying `il.ff` explicitly supplies the
`NA-CT` bond, `NA-CT-CT` angle, imidazolium-ring/`NA-CT-CT` proper torsions,
and ordinary alcohol/ether bond, angle, and proper terms. This makes CL&P V a
strong source for ring-side and ordinary functional-group analogues.

It is not an exact model of xpoly's reacted center. The xpoly center is
`N+-CH2-CH(OH)-O-polyether`: its second carbon is simultaneously substituted
by hydroxyl and ether oxygen, rather than being the terminal `CH2OH` carbon in
the CL&P V hydroxyethyl model. Consequently, the coupled torsions around
`NA-CT-CO`, `CT-CO-OH`, and `CT-CO-OS` still require explicit analogue
assessment or local QM evidence. Individual ordinary OPLS/CL&P terms may be
inherited only where the typed four-atom environment is genuinely equivalent.

The preferred discussion baseline is therefore a source-aware hybrid:
remote polymer and polyether terms from GROMACS OPLS-AA; source-verified
imidazolium and alkylsulfonate terms from a named CL&P version; whole reacted
fragment constrained RESP with the requested net charge of +2; and a small,
audited junction parameter set for interactions not exactly represented in
either source. Uniform 0.8 ionic charge scaling remains a separate model
variant and is not combined silently with the integer-charge RESP model.

The experimental junction-audit code and ongoing QForce calculations remain
diagnostic evidence only. They are not connected to the production CLI and
do not alter the active goal's completion criteria without a later explicit
decision.

The constrained endpoint QForce experiment subsequently completed and was
rejected by its own quality gates. Two of the three scanned target torsions
had `R-squared < 0.9`, and the resulting RB coefficients were orders of
magnitude outside a physically credible force-field range. The audit is
`comparison/qm_bonded_parameterization/qforce_literal_endpoint_probe/`
`constrained_qforce_audit.json` and records `accepted=false`. No fitted term
from this experiment is installed in a production force field. This failure
is useful evidence that the coupled reacted-center torsions require a better
defined fitting model, scan treatment, and validation rather than automatic
parameter insertion.

### 2026-08-21: Literature evidence is not an implementation instruction

The user reiterated that the expanded command-like text in the earlier
ChatGPT reply was accidental. The supplied literature review is evidence for
discussion, not authorization to modify the production topology or to make a
particular parameter audit a formal goal gate.

The practical conclusion from the literature and the current system181
topology is nevertheless stronger than the earlier blanket compatibility
concern. A covalent OPLS-AA/CL&P partition is a defensible model architecture,
but compatibility must be established at the actual chemical boundary. For
systems 181/271/361, chloride, the remote alkylsulfonate environment, and the
remote imidazolium environment are not the principal unresolved chemistry.
The remaining production blocker is concentrated in the reacted
`XINA-CT-CO-(OH/OS)` path, corresponding to
`imidazolium-N+-CH2-CH(OH)-O-polyether`, plus the separately identified
neutral-polymer torsion.

The preferred strategy remains a source-aware hybrid: preserve native
GROMACS OPLS-AA for remote neutral polymer/polyether regions; use a named,
versioned CL&P source only for chemically represented ionic environments;
retain the whole reacted-fragment constrained RESP fit at net charge `+2`;
and determine only the genuinely new junction bonded terms using exact
source matches or validated local QM fits. The literature precedent changes
the feasibility assessment, but it does not convert a hydroxyethylimidazolium
analogue into an exact parameter for the substituted hemiacetal-like center.

No uniform `0.8` charge scaling is implied. Such scaling would be a separate
electrostatic model requiring consistent treatment of cations and anions and
independent validation. No production code or force-field row is changed as
a consequence of this discussion alone.

### 2026-08-21: LigParGen and ACPYPE/GAFF2 junction comparisons

The charged endpoint model used for the comparison is
`CC(C)n1c[n+](CC(O)OC)cc1`, with an authoritative user-supplied net charge of
`+1`. LigParGen was run through its installed command-line interface with the
user charge supplied explicitly. Its internal message that an automatic
charge guess was zero is therefore informational rather than a charge-input
failure. Both a SMILES input and an ORCA-coordinate MOL input generated the
same 18 target-center proper occurrences, the same RB coefficients, 63
`1-4` pairs, and a final charge sum of `+1`.

LigParGen therefore does provide a complete OPLS/BOSS-style analogue model,
including the local `HO...OS` 1-4 pair. It does not, however, provide a
validated parameter for the present reacted junction. When its target proper
terms were evaluated over the xpoly constrained-RESP/native-GROMACS
background, none of the three accepted ORCA relaxed scans passed the profile
gates. The constrained-relaxation R-squared values were approximately
`-1.01`, `-15.93`, and `-6.42` for `XINA-CT`, `CT-CO`, and `CO-OH`,
respectively. Removing the `HO...OS` pair as a diagnostic did not repair the
model. The LigParGen terms remain recorded candidates and are not installed.

The accepted ORCA scan trajectories were also checked for continuity. No
non-target proper showed a frame-to-frame jump greater than `60 degrees`.
The `XINA-CT` and `CT-CO` QM profiles can each be represented well by a pure
RB curve (`R-squared = 0.976` and `0.957`), whereas the relaxed `CO-OH`
profile is strongly asymmetric and coupled (`R-squared = 0.248` for a pure
RB-only representation). This rules out a gross stitched-scan discontinuity
as the general explanation, while identifying `CO-OH` as requiring a more
expressive or more explicitly coupled local model.

ACPYPE 2023.10.27 was then run with Antechamber/GAFF2 on the same ORCA
geometry and explicit net charge `+1`. Native `GAFF2 + AM1-BCC` produced a
complete 30-atom topology with 30 bonds, 53 angles, 68 RB proper records, 63
`1-4` pairs, and five impropers; `tleap` reported that the unit was complete.
Completeness did not imply transferability. After constrained local GROMACS
relaxation, the three scan R-squared values were approximately `-0.61`,
`0.71`, and `-8.34`, so the native GAFF2 small-molecule model also failed the
direct QM-profile gate, most severely around `CO-OH`.

The xpoly constrained RESP charges were then supplied through the proper
ACPYPE route: a charge-bearing MOL2 followed by
`acpype -c user -n 1 -a gaff2`. ACPYPE explicitly reported that it read the
user charges. Its generated atom types and all bonded/pair records were
identical to the AM1-BCC topology, while the final charge was `+1.000000`.
The maximum per-atom difference from the independently written xpoly-RESP
diagnostic topology was only about `2.9e-6 e`, due to ACPYPE's final decimal
charge balancing. The RESP-GAFF2 diagnostic still failed all scan gates;
zeroing the 22 target-center periodic lines did not repair it. Consequently,
neither LigParGen nor generic GAFF2 should be described as intrinsically bad,
but neither generic analogue is an acceptable direct parameter source for
this particular `imidazolium-N+-CH2-CH(OH)-O-polyether` junction.

The next parameterization attempt must retain the explicit source distinction:
generic-program output is a prior or comparison model, while installation
requires a junction-specific QM fit and an independent GROMACS profile gate.

### 2026-08-21: Restricted AmberTools Paramfit test and current force-field boundary

After the direct LigParGen and ACPYPE/GAFF2 analogue models failed the QM
profile gates, AmberTools `paramfit` was tested as a junction-specific fitting
route. The training set contained all 36 accepted structures from the three
ORCA relaxed scans (`XINA-CT`, `CT-CO`, and `CO-OH`; 12 structures per scan).
The molecular geometry, GAFF2 bonded/nonbonded background, and xpoly
constrained RESP charges were held fixed. Only 13 selected reacted-center
proper-dihedral force constants were optimized; multiplicities and phases
were not released.

This restricted fit did not pass. The initial whole-training-set
`R-squared` was `0.196297`, and the fitted value was only `0.2705` despite
23,871 fitness evaluations. Paramfit also reported inadequate angular
sampling for six selected torsion classes. Several optimized coefficients
became physically suspect, including `na-c3-c3-h2` at
`10.2130 kcal/mol` and the `n=3` `os-c3-c3-h1` term at
`-6.0243 kcal/mol`. These results are retained only as a rejected diagnostic;
no fitted row has been installed into an xpoly or GROMACS force-field file.

The combined evidence is now sufficient to reject three simple routes for
this reacted junction: direct LigParGen/BOSS analogue transfer, direct
ACPYPE/GAFF2 analogue transfer (with either AM1-BCC or the xpoly RESP
charges), and a 13-parameter fit against the present sparse one-dimensional
scan set. This is not evidence that LigParGen, GAFF2, or Paramfit are generally
unreliable. It shows that the current 36-frame data set does not independently
identify the coupled local torsions and nonbonded contributions around the
stereogenic `CH(OH)(OR)` center.

The only defensible continuation is a more informative bespoke training set,
such as denser scans from multiple conformers and a coupled two-dimensional
scan around the `CT-CO`/`CO-OH` region, followed by a lower-dimensional,
regularized fit and independent holdout validation. This is classified as
`parameterization_required`, not as evidence that the chemistry or xpoly
workflow is intrinsically blocked. Stage 1 remains pending until the new
junction terms pass validation; the formal membrane build must not be started
with guessed junction parameters.

The user emphasized an important interpretation: historical OPLS-AA, CL&P,
and GAFF2 parameter sets could not have anticipated every subsequently
synthesized reacted structure. Missing transferable torsions for
`imidazolium-N+-CH2-CH(OH)-O-polyether` are therefore a normal force-field
extension problem. The failed analogue tests delimit what cannot be inherited;
they do not justify abandoning the system. Xpoly should preserve all validated
native terms and parameterize only the genuinely new local interactions.

The fallback policy was also clarified. If all reasonable junction-specific
parameterization attempts ultimately fail, LigParGen may be used to supply a
complete, runnable provisional topology. Such use must be labeled
`provisional_transferability_limited_fallback`; its parameter provenance and
the failed QM-profile metrics must remain visible. A runnable topology is not
evidence of accurate junction energetics, so structural-workflow validation
and quantitative physical-property validation must be reported separately.

This fallback is not activated while a credible accurate parameterization
route remains. The effective-central-bond Fourier diagnostic already shows
substantial predictive signal on the native GROMACS background, so the strict
path continues through explicit GROMACS validation and independent profile
checks before any fallback decision is made.

### 2026-08-21: Accepted effective-central-bond junction fit

The reacted endpoint was reparameterized using a deliberately lower-dimensional
model. Instead of treating every proper quartet around a rotatable bond as an
independent parameter, one audited reference quartet was selected for each of
the `XINA-CT`, `CT-CO`, and `CO-OH` central bonds. Each effective bond potential
uses three GROMACS function-9 periodic terms with fitted phase and force
constant. Other missing quartet occurrences around the same bond are covered
by that effective central-bond model and do not receive duplicate torsion
energy terms.

The fit retained the native GROMACS OPLS-AA/CL&P bonded and nonbonded
background, the accepted `CO-CT-XINA` QM angle parameter, the xpoly constrained
RESP charges at exact net charge `+1`, and standard OPLS `1-4` generation. A
three-fold interleaved-angle cross-validation selected `ridge=0.2` before the
final fit. The complete 12-iteration trajectory was retained, and a predefined
selection policy chose the best iteration that passed every hard profile gate,
rather than automatically accepting the last iteration.

Iteration 11 passed. Relaxed GROMACS-vs-ORCA profile results were:

```text
central bond  R-squared  RMSE (kJ/mol)  max abs residual (kJ/mol)
XINA-CT       0.915655   1.061900       1.923073
CT-CO         0.984782   0.731707       1.540099
CO-OH         0.994893   0.398024       0.765330
```

All fitted periodic force constants were below `25.315 kJ/mol`, and all charge,
topology, cross-validation, RMSE, maximum-residual, and force-constant gates
passed. The accepted audit is
`comparison/qm_bonded_parameterization/effective_periodic_native_v4_audit.json`;
the selected endpoint topology is `effective_fitted_011.top`. This removes the
need to activate the provisional LigParGen fallback for the three tested
junction center bonds. Production installation still requires graph-aware
projection onto both symmetric junctions of the full crosslinked residue and a
fresh `pdb2gmx` parameter-completeness gate.

### 2026-08-22: Production projection and publication-scope discussion

The user expressed concern that the large amount of work might still not lead
to a publishable paper or a strong journal. Work volume by itself cannot
guarantee publication. The defensible publication strategy is to freeze a
clear first-paper scope: demonstrate a reproducible chemistry-to-topology and
dry-membrane workflow, retain transparent parameter provenance and rejected
routes, validate multiple chemically distinct systems, and separate structural
workflow validation from later experimental-property validation. The first
paper need not claim universal support for every crosslink chemistry. A method
with explicit applicability limits and a strong benchmark matrix is more
defensible than a broader but weakly audited claim.

The accepted junction fit has now been projected onto a real two-ended
system181 `pdb2gmx` topology with a new graph-aware postprocessor. For each
special-bond endpoint, it identifies the `XINA-CT`, `CT-CO`, and `CO-OH`
central bonds from topology connectivity, removes only the proper occurrences
covered by the accepted effective model, preserves native OPLS-AA/CL&P terms
and all generated `1-4` pairs, and inserts the accepted function-9 periodic
terms plus the accepted `CO-CT-XINA` angle. The two-endpoint smoke test removed
exactly 22 unresolved junction propers and two unresolved junction angles.

The remaining 138 unresolved occurrences were independently classified as the
ordinary neutral-polymer class `HC-CT-CT-NA`, rather than being hidden under
the junction model. An already completed 12-point ORCA relaxed scan of the
neutral CU model was fitted using the same one-effective-potential-per-central-
bond policy. Iteration 5 passed all gates: relaxed-profile `R^2=0.976198`,
`RMSE=1.01069 kJ/mol`, maximum absolute residual `2.08138 kJ/mol`, three-fold
cross-validation `R^2=0.948017`, and maximum periodic force constant
`9.87995 kJ/mol`. The MOL2 aromatic graph was read without RDKit kekulization
because its explicit `N.ar` representation cannot be uniquely kekulized; atom
order, bonds, and aromatic flags were retained and audited.

After installing both accepted models, the real system181 smoke topology
passed GROMACS 2024.4 `grompp` with zero missing bonded parameters. The two
remaining warnings are expected for this pre-production smoke model: net
charge `+2` before adding two chloride counterions, and a long excluded-atom
distance in the unrelaxed raw geometry. Relevant audits are:

```text
comparison/qm_bonded_parameterization/effective_periodic_native_v4_audit.json
comparison/qm_bonded_parameterization/neutral_backbone/effective_periodic_fit_v1_audit.json
topology_smoke_system181/effective_qm_projection_v2/effective_projection_audit.json
```
## 2026-08-22: Publication Scope, Frequency Gate, And Formal Imidazole Dry2D Path

- The amount of implementation work alone does not guarantee publication. A defensible first-paper scope should emphasize a reproducible chemistry-to-topology-to-dry-membrane mainline, explicit parameter provenance and failure gates, and validation across chemically distinct systems. Additional reaction-builder modes and broad experimental-property prediction should not be allowed to obscure this core contribution.
- The imidazole-series RESP frequency audit does not contain a significant imaginary mode. The branch model has one low numerical mode at `-6.65 cm^-1`; the explicit failure threshold is `< -20 cm^-1`, so it is retained in the audit and accepted as a flexible/numerical near-zero mode rather than hidden or treated as an ORCA failure. All other RESP models have no negative frequencies.
- After atom typing and force-field confirmation, systems 181/271/361 must follow the previously validated polyethylene-pyridine dry 2D membrane production path. A shortened or chemistry-specific substitute is not acceptable. The required path is PolyConf-compatible chain generation and strict packing, uncrosslinked dry EM plus formal 11 ns annealing, selection from the annealed coordinates, balanced xy-only crosslink selection, reaction/specbond topology construction, 240 chloride counterions, InterMol/LAMMPS cleanup, residual xpoly repair, final GROMACS EM, and full geometry/charge/connectivity QC.
- A pre-run audit found that the general entry point still wrote a 5 ps debug first-dry anneal. This was corrected to use the validated `dt=0.001 ps`, `nsteps=11000000` schedule (`300 -> 1500 -> 1500 -> 300 -> 300 -> 1500 -> 1500 -> 300 K`) and a post-annealing EM. The selector continues to consume `first_dry_post_em.gro`, which now represents the formal annealed uncrosslinked membrane rather than a short debug trajectory.
- Formal first-dry `pdb2gmx` writes one included chain ITP per polymer molecule. The accepted ordinary-chain effective QM potential therefore has to be projected into every included chain ITP, not only the top-level `topol.top`. For system181, this removes 5410 unresolved RB occurrences and installs 8100 explicit periodic rows over the corresponding central bonds. This split-topology behavior is now audited per ITP; missing parameters are still rejected by `grompp` rather than suppressed.

### 2026-08-22: Why the formal system181 run started improving

The observed improvement did not come from relaxing geometry gates, increasing
the accepted force threshold, or applying an unrecorded coordinate edit. It
came from three concrete corrections. First, Foyer remains an atom-typing
engine, while bonded terms are resolved through the explicit chain `Foyer type
-> GROMACS atom-type row -> GROMACS bonded class -> GROMACS parameter`. Second,
the genuinely absent reacted-junction and neutral-backbone torsions are supplied
by accepted, audited ORCA-derived effective periodic models instead of unrelated
generic torsions. Third, those models are now installed into every chain ITP
actually included by the formal topology.

The production order was also restored to the validated membrane route:
ordinary first-dry EM, formal 11 ns dry annealing, and post-annealing EM before
balanced crosslink selection. The first system181 EM converged to
`Fmax=489.86789 kJ mol^-1 nm^-1` and entered the formal 11 ns GPU-accelerated
annealing run. This is only an intermediate success: acceptance still requires
post-annealing EM, crosslink insertion and neutralization, topology and cleanup
gates, and final bond/angle/piercing/connectivity QC.

### 2026-08-22: Counterion lifecycle and checkpoint-safe recovery

A runtime audit found that the active implementation inserted the expected
chloride counterions only after covalent cleanup. This contradicted the formal
goal order, in which the complete neutralized topology must enter InterMol and
LAMMPS. The general flow was corrected to `topology gate -> insert and audit
counterions -> pre-cleanup QC -> InterMol/LAMMPS cleanup -> verify that the same
counterions survived -> final GROMACS EM`. Insertion is now idempotent: an exact
existing GRO/topology chloride population is reused, while partial or mismatched
populations are rejected rather than duplicated. For the imidazole targets the
contract remains `+240` before ions, exactly `240 Cl-`, and effective total
charge zero.

The controlled restart also exposed two auditability issues. Segmented annealing
formerly restarted its JSON segment numbering at one, and the first-dry entry
point reran an already converged EM before reading the annealing checkpoint.
Segment records are now retained and numbering continues monotonically. A
checkpoint-recovery branch verifies the annealing MDP hash, accepted installed
topology parameters, the existing checkpoint, and a matching converged EM GRO
and GROMACS log before reusing the EM. The real system181 recovery identified
the preserved EM at `Fmax=489.86789 kJ mol^-1 nm^-1` and resumed the trajectory
at `6247.2 ps`. These changes passed 125 active-mainline tests and the frozen
`dry2d-v1.0.0-20260820` checksum verifier.

### 2026-08-22: Formal make_dry must precede residual repair

The first system181 post-crosslink attempt initially appeared healthy because
the legacy short-soft repair reduced several thousand raw bond failures to one
or two and kept the all-bond piercing count at zero. Runtime command inspection,
however, showed that this branch was executing serial `lmp` calls directly from
the residual repair loop. It had not first executed the goal-required formal
make_dry profile: InterMol bonded terms, soft pair potential, z walls, initial
minimization, 1000 K xy-coupled NPT for 200 ps at 1 fs, final minimization, and
eight MPI ranks. Repeated short-soft improvement is therefore not sufficient
evidence that the formal cleanup contract passed.

The integrated cleanup entry point now makes the formal make_dry stage a
mandatory predecessor of bond/angle/piercing QC and conditional local repair.
It records source GRO/topology SHA-256 values, the exact prepare and LAMMPS
commands, rank count, run length, engine health, and output paths. A completed
result is reused only when both input hashes, eight-rank requirement, 200000-step
requirement, and formal audits match. The interrupted legacy branch was retained
as diagnostic evidence, while formal system181 execution will restart from the
already accepted topology and neutralized raw structure. The correction passes
126 mainline tests and leaves the frozen `dry2d-v1.0.0-20260820` verifier at
`PASS`.

### 2026-08-22: Complete-ring planarity versus local improper warnings

The first formal system181 post-make_dry cleanup reached all core local gates:
`bond_fail=0`, `angle_fail=0`, `piercing=0`, and
`Fmax=75.678108 kJ mol^-1 nm^-1`. It was nevertheless rejected because the old
four-atom improper-distance diagnostic classified 143 finite-stiffness local
deviations as planarity failures. That diagnostic is not the same as the goal's
hard requirement that every complete aromatic ring remain planar.

The membrane complete-ring detector was also found to search only six-membered
rings, so it returned no rings for the imidazole/pyrrole system. The detector now
supports induced five- and six-membered C/N aromatic-like rings. On the actual
system181 final EM structure it finds all 1500 five-membered rings, with zero
failures, three warnings, and a maximum atom distance from the best-fit ring
plane of `0.1151 A`; z-crossing bonds and out-of-box atoms are both zero. The
acceptance policy now follows the written goal: local improper deviations remain
audited warnings, while complete-ring planarity is the hard gate. Bond, angle,
all-bond piercing, membrane geometry, and force gates remain unchanged. The
changes pass 128 mainline tests and the frozen baseline verifier remains
`PASS`.

The neutral final system181 membrane initially reported two out-of-box atoms.
Both had an x coordinate written as `5.842 nm` in GRO while the box length was
`5.84170 nm`, an apparent excess of only `0.00030 nm` caused by GRO's
three-decimal coordinate representation. The old default tolerance
(`0.00010 nm`) was smaller than half one GRO coordinate unit and therefore
classified ordinary boundary rounding as a physical escape. The default is now
`0.00051 nm`, just above the `0.00050 nm` half-quantization bound. With this
representation-aware tolerance, system181's neutral final validation passes:
240 chloride ions, zero effective charge, `bond_fail=0`, `angle_fail=0`,
`piercing=0`, zero z-crossing bonds, zero physical out-of-box atoms, zero
complete-ring planarity failures, and `Fmax=76.873329 kJ mol^-1 nm^-1`.

### 2026-08-22: Generalized final QC and pinned-v5 candidate recovery

The completed system181 11 ns post-crosslink anneal passed the force and full
geometry gates (`Fmax=455.74457`, no missing parameters, bond failures, angle
failures, all-bond ring piercing, z-crossing bonds, out-of-box atoms, or
complete-ring planarity failures). The historical dry-membrane QC script,
however, recognized only the old `2C*` crosslinker names and therefore counted
the generalized xpoly `XLK` residues as zero. A non-destructive xpoly adapter
now accepts an explicit crosslinker residue name and retains the reference
density, thickness, spatial-bin, and scoring definitions. It correctly counts
120 `XLK` residues.

The corrected audit showed a genuine final-selection failure rather than a
simulation failure: candidate 0 had `xl_xy5_cv=0.55277` and
`thickness_cv=0.04108`, above the respective hard limits 0.40 and 0.035. A scan
of 41 terminal trajectory frames found no frame passing both limits, so the
thresholds were not weakened and the trajectory was not extended blindly.
Code inspection then found that the active integrated entry point used a
simplified deterministic selector which enforced chain quotas, pair coverage,
and distance windows but omitted the full pinned-v5 xy/z spatial objective.

The v5 adapter was generalized to support per-precursor attachment atoms and
product residues, such as `N01 -> N12/B01` through `N08 -> N82/B08`, while
retaining its old single-name interface. On the real system181 first-dry
structure, the checksum-pinned `xlink_full_pipeline_v5.py` selected 120 links
with exact 24-endpoint quotas on every chain, all 45 chain pairs covered,
maximum pair multiplicity 3, minimum partner degree 9, no duplicate endpoints,
predicted `xy 5x5 CV=0.16667`, and predicted `z 10-bin CV=0.17480`.

Candidate semantics were also separated: crosslink-network candidate indices
now vary the selector while all candidates share packing candidate index zero
and the same accepted first-dry 11 ns source membrane. This avoids confounding
network selection with independent packing variation. The changes pass 129
mainline tests and the frozen `dry2d-v1.0.0-20260820` verifier remains `PASS`.
The first formal v5 candidate initially hit the expected sandbox PMIx socket
restriction; rerunning outside the sandbox started the eight-rank LAMMPS job
normally (`1x2x4` MPI grid, 29600 atoms, 30970 bonds). This was an execution-
environment issue, not an InterMol, topology, or molecular-structure failure.
### 2026-08-22: Post-annealing periodic-coordinate and checkpoint-provenance correction

System181 candidate_01 completed its first 11 ns post-crosslink annealing run
with clean bonded/piercing/planarity QC and all final membrane-uniformity hard
gates, but 26 atoms lay only slightly outside the primary x/y cell.  These are
periodic-coordinate representation events rather than non-periodic z failures.
An initial atom-wise x/y wrapping experiment was rejected as the authoritative
geometry-QC representation because a single connected periodic network can be
visually split at the box boundary.  The workflow now keeps the unmodified
post-EM coordinates for MIC-aware topology/geometry QC, reports periodic x/y
coordinates outside the primary cell separately, retains non-periodic z
out-of-box coordinates as a hard failure, and writes wrapped simulation and
xy-unwrapped visualization copies only as explicitly labelled derivatives.

The rerun also exposed a more important restart bug.  A newly generated clean
LAMMPS/xpoly endpoint was combined with an already completed GROMACS annealing
checkpoint because the segmented runner had checked only the annealing MDP hash
and checkpoint time.  The mixed provenance produced an invalid post-EM endpoint
(`Fmax=1.1505078e8`, with widespread geometry failures).  Restart acceptance now
requires matching SHA-256 values for the pre-annealing coordinates, topology,
and MDP.  On any mismatch, the checkpoint, previous checkpoint, terminal GRO,
and segment audit are archived under `stale_provenance_*` before a new trajectory
starts.  Tests cover both matching resume and changed-coordinate rejection.
After these changes the mainline suite reports 132 passing tests and the frozen
`dry2d-v1.0.0-20260820` baseline still verifies.  A new provenance-consistent
system181 candidate_01 11 ns trajectory has started from a pre-EM endpoint with
`Fmax=259.75113`; its first segment reached 353.8 ps with a valid checkpoint.

### 2026-08-22: System181 accepted candidate and shared first-dry provenance

The provenance-consistent candidate_01 trajectory ultimately remained clean by
bond, angle, piercing, force, and complete-ring planarity criteria, but failed
the unchanged final in-plane crosslink-uniformity gate (`xl_xy5_cv=0.527`).
Candidate_03 was rejected before the expensive post-crosslink anneal because
its pre-annealing spatial metrics were already outside the useful margin.  This
supports using pre-annealing uniformity as a cost-saving screen, while retaining
the formal post-annealing hard gates as the only final acceptance decision.

System181 candidate_02 completed the provenance-consistent 11 ns anneal and
ordinary post-EM with `Fmax=492.39276`, zero missing parameters, zero bond and
angle failures, zero all-bond ring piercings, zero complete-ring planarity
failures, and zero non-periodic z boundary failures.  Its wrapped production
structure has zero atoms outside the primary cell.  It passes every unchanged
uniformity gate: 120 crosslinkers, endpoint CV 0, all 45 chain pairs covered,
maximum pair multiplicity 4, minimum partner degree 9, `xl_xy5_cv=0.38640`,
`xl_z10_cv=0.25`, `thickness_cv=0.02997`, and `inplane_ratio=1.00610`.
The selected production GRO is therefore accepted, and a no-execution
consolidation run now reports the top-level dry2d completion audit as accepted.

The first uncrosslinked 11 ns membrane is invariant across network candidates.
The mainline now supports hash-audited reuse of that accepted structure and
topology for subsequent candidates.  Candidate indices consequently alter only
the balanced crosslink network, not packing or the relaxed uncrosslinked source.
This also prevents a plan-only consolidation command from overwriting a valid
first-dry audit.  The updated suite has 134 passing tests, and the frozen
`dry2d-v1.0.0-20260820` baseline remains `PASS`.

### 2026-08-22: Location and chemistry of the accepted imidazole system181 membrane

The corrected imidazole-series system181 result is stored under
`runs/imidazole_series_dry2d_20260821/system181/`.  Candidate_02 is the only one
of the first three network candidates that passed every final hard gate.  The
system-level production directory is `system181/make_membrane_crosslinked/` and
contains `selected_dry_crosslinked_membrane.gro`, `topol.top`, candidate scores,
and completion audits.

The audited CRU contains one zwitterionic substituted imidazolium CU,
eight equivalent neutral imidazole CUs, and one terminal heteroaromatic CU:
`[*]C(n1c[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]`, eight copies of
`[*]C(n1cncc1)C[*]`, and `[*]C(n1cccc1)C[*]`.  Branching is allowed at CU
indices 1 through 8 using
`[*:1]C(n1c[n+]([*:3])cc1)C[*:2]`.  The bifunctional crosslinker is
`[*:1]CC(O)OCCOCCOCCOCCOCCOCCOC(O)C[*:2]`, with reacted crosslinker charge
`+2`.  All ten CU charges are zero, physical end caps are H, and each CU uses
`[C[*]]` as its RESP cap.  The formal membrane contains 10 chains, 150 CUs per
chain, 120 crosslinkers, and 240 chloride counterions.

### 2026-08-22: Imidazole system271 accepted candidate

System271 candidate_00 completed chemistry, topology, cleanup, neutralization,
and the formal 11 ns post-crosslink anneal, but was rejected only by the final
in-plane crosslink-uniformity gate (`xl_xy5_cv=0.46022 > 0.40`).  Candidate_01
reused the same checksum-audited first-dry 11 ns membrane, changed only the v5
balanced crosslink-network selection, and passed the complete formal workflow.

After the 11 ns anneal and ordinary post-EM, candidate_01 has `Fmax=482.81265`,
zero missing bonded parameters, zero bond failures, zero angle failures, zero
all-bond ring piercings, zero complete-ring planarity failures, and zero
non-periodic z-boundary failures.  Its wrapped production copy has no atoms
outside the primary cell.  The unchanged final network and membrane gates also
pass: 120 crosslinkers, endpoint CV 0, 44 chain pairs covered, maximum pair
multiplicity 5, minimum partner degree 8, `xl_xy5_cv=0.29463`,
`xl_z10_cv=0.27131`, `thickness_cv=0.02768`, and
`inplane_ratio=1.03705`.  The system-level selector therefore accepted
candidate_01 and copied its production package to
`runs/imidazole_series_dry2d_20260821/system271/make_membrane_crosslinked/`.

### 2026-08-22: Why system361 required another network candidate

System361 candidate_00 passed chemistry, parameter completeness, specbond,
neutralization, LAMMPS/xpoly cleanup, post-crosslink 11 ns annealing, ordinary
post-EM, and every final geometry gate.  Its post-EM result had
`Fmax=464.7627`, zero missing parameters, zero bond and angle failures, zero
all-bond ring piercings, and zero complete-ring planarity failures.  It was
rejected solely because `xl_xy5_cv=0.44488` exceeded the unchanged `0.40`
in-plane crosslink-uniformity limit; all other network and membrane hard gates
passed.

Candidate choice is difficult because selector-bin uniformity before reaction
is informative but not identical to the final linker-center distribution after
insertion, cleanup, box relaxation, and 11 ns annealing.  Candidates 01 through
05 were therefore generated from the same checksum-audited first-dry membrane,
with chemistry and coordinates otherwise fixed.  Their actual raw
linker-center metrics were screened before expensive production runs.
Candidate_03 had the best selector-grid preview but poor actual raw thickness
and xy metrics, so it was stopped after a successful topology/cleanup test.
Candidate_04 provided the best balanced raw compromise (`xl_xy5_cv=0.3062`,
`xl_z10_cv=0.4441`, `thickness_cv=0.0327`) and entered formal validation.  Its
cleanup and neutral final EM passed (`Fmax=82.265686`, zero missing/bond/angle/
piercing failures).  The formal 11 ns anneal subsequently completed normally.

### 2026-08-23: System361 and imidazole-series final acceptance

System361 candidate_04 passed the post-annealing ordinary EM with
`Fmax=492.42706`.  Parameter, bond, angle, all-bond piercing, complete-ring
planarity, wrapped out-of-box, and non-periodic z-crossing failure counts are
all zero.  Its unchanged final hard-gate metrics are 120 crosslinkers,
endpoint CV 0, 43 chain pairs covered, maximum pair multiplicity 5, minimum
partner degree 8, `xl_xy5_cv=0.34359`, `xl_z10_cv=0.24438`,
`thickness_cv=0.03229`, and `inplane_ratio=1.01249`.  It was promoted to
`runs/imidazole_series_dry2d_20260821/system361/make_membrane_crosslinked/`.

An independent topology-graph audit was rerun on every selected production
GRO/topology pair.  After excluding 240 chloride ions, each of systems 181,
271, and 361 has exactly one covalent component containing all polymer and
crosslinker atoms; every one of the 120 XLK residues has exactly two external
covalent bonds.  The selected candidates are 02, 01, and 04 respectively.
All three have 120 crosslinkers, 240 chloride ions, neutral total charge, zero
missing parameters, zero bond failures, zero angle failures, zero ring
piercings, and zero complete-ring planarity failures after formal annealing and
ordinary EM.

The series-level comparison and completion audit are stored under
`runs/imidazole_series_dry2d_20260821/comparison/`.  Per-system
`required_output_manifest.json` files include checksums for chemistry, RESP,
typing, force-field, RTP/HDB/specbond, build, selector, cleanup, annealing, and
selected production artifacts.  The full active test suite reports 134 passed,
and the frozen `dry2d-v1.0.0-20260820` baseline verifier remains `PASS`.

### 2026-08-23: Ensemble used for post-crosslink annealing

The formal 11 ns post-crosslink annealing is best described as a
time-dependent, semi-isotropic NPT-like relaxation rather than a stationary
three-dimensional NPT production ensemble.  GROMACS uses the MD integrator,
`V-rescale` temperature coupling, and an eight-point 300/1500 K annealing
schedule.  Berendsen semi-isotropic pressure coupling is enabled, but only the
xy area can change: `compressibility = 4.5e-5 0.0`, while z is nonperiodic,
fixed in extent, and bounded by two 12-6 walls (`pbc = xy`, `nwall = 2`,
`ewald-geometry = 3dc`).  The configured reference pressures are
`ref_p = 100.0 0.0` bar.  Because temperature is deliberately varied and the
Berendsen barostat does not generate a rigorous equilibrium NPT distribution,
this stage is an annealing/densification protocol, not a source of equilibrium
NPT observables.

The two walls are continuous GROMACS planes at `z=0` and `z=Lz`, not explicit
mobile wall atoms.  Both use the force-field atom type `W` with
`sigma=0.3190 nm`, `epsilon=0.6500 kJ/mol`, zero mass, and zero charge.  With
`wall-type=12-6`, each particle interacts with the wall through a direct LJ
potential based on its z distance and the OPLS geometric combination rule.
`wall-r-linpot=0.2 nm` replaces the singular short-range part by a linear
continuation with constant force.  `wall-density` is intentionally absent
because it applies only to integrated 9-3 and 10-4 walls, not the direct 12-6
wall.  The slab correction is `ewald-geometry=3dc`.

Visual inspection suggested that the vacuum gaps between the membrane and the
walls might be too large.  Direct measurement of the selected production GROs
shows lower/upper gaps from the most extreme non-chloride atom of
`0.785/0.275 nm` (181), `0.299/0.555 nm` (271), and `0.610/0.268 nm` (361).
Using the 1st-to-99th percentile z interval to represent the bulk rough
surfaces gives lower/upper gaps of about `1.310/0.749 nm`, `0.949/1.100 nm`,
and `1.313/0.777 nm`, respectively.  Thus the apparent empty region is partly
surface roughness: a few protruding atoms already approach the wall closely.
Any future z-box reduction should therefore be based on a density-profile or
percentile-surface criterion with a minimum LJ-safe margin, followed by a new
EM/annealing/QC run, rather than simply cutting the box by eye.

The remaining z space also has a useful mechanical role under the current
barostat: only xy is compressible, so further annealing can reduce membrane
area while allowing the crosslinked network to become thicker in z.  This is
already observed.  From the pre-annealing input to the 11 ns endpoint, the xy
areas changed from `39.347` to `23.874 nm2` (181), `43.113` to `24.580 nm2`
(271), and `40.652` to `25.239 nm2` (361).  At the same time, the 1st-to-99th
percentile non-chloride z thicknesses increased from `11.492` to `12.701 nm`,
`12.672` to `13.379 nm`, and `13.709` to `14.293 nm`, respectively.  For 361,
the mean Box-X values over the last ten segmented annealing jobs still fell
monotonically from about `5.691` to `5.040 nm`, so the area had not established
a clear plateau by 11 ns.  Continued annealing may therefore densify the xy
plane further and consume part of the apparent wall gap.  Continuation should
be governed by an area-versus-time plateau criterion plus repeated geometry,
wall-contact, uniformity, and final-EM QC; it should not be continued solely
until an arbitrarily small area is reached under the 100 bar Berendsen target.

Follow-up decision: extend the post-crosslink annealing for systems 181, 271,
and 361 because their xy areas had not reached a clear plateau by 11 ns.  The
continuation must start from copies of the accepted checkpoints and must not
overwrite the currently accepted production structures.  Track xy area,
area-drift rate, percentile membrane thickness, both wall gaps, pressure and
wall-contact diagnostics during the continuation.  A provisional convergence
criterion is an xy-area drift below approximately `0.5%/ns` over the final
`1-2 ns`; the criterion should be reviewed against the observed fluctuations.
After convergence, run ordinary GROMACS EM and repeat parameter, bond, angle,
all-bond piercing, complete-ring planarity, box-boundary, charge,
connectivity, and membrane-uniformity QC before promoting any continued result.

### 2026-08-23: Relationship between xpoly and OpenFF

OpenFF and xpoly solve overlapping but different layers of the problem.  The
OpenFF Toolkit represents an already defined molecular graph with explicit
elements, connectivity, bond orders, formal charges, and stereochemistry.
SMIRNOFF then assigns parameters directly through SMIRKS chemical perception,
without a traditional atom-type layer, and Interchange exports a parametrized
topology to engines including GROMACS and OpenMM.  This makes an already-built
reacted junction flexible to parameterize when the selected OFFXML contains
appropriate chemical patterns.  OpenFF's own modelling documentation also
states that the Toolkit intentionally does not provide general system
generation.  Current general-polymer PDB handling has additional template and
chemical-identity requirements, and Interchange documents performance limits
for large polymer topologies.

xpoly's defensible contribution is therefore not a claim to outperform OpenFF
at generic chemical perception.  It is a domain-specific, end-to-end compiler
and validation workflow for crosslinked polymers:

- CRU/CU, directional ports, physical caps, RESP caps, branch states, reacted
  crosslinkers, charges, chain count, degree of polymerization, and crosslink
  count form one auditable chemical/build input;
- ordinary, terminal, and reacted residue states and their capped QM/RESP
  models are generated with explicit net-charge and atom-equivalence
  constraints;
- chain packing, 2D-aware balanced network selection, reaction application,
  counterion insertion, RTP/HDB/specbond construction, and topology gates are
  linked into one workflow;
- overlap, bad bonded geometry, and all-bond ring piercing are repaired and
  rechecked through LAMMPS/GROMACS cleanup;
- final force, geometry, planarity, boundary, charge, connectivity, membrane
  uniformity, provenance, checksum, and regression evidence are emitted as
  machine-readable audits.

OpenFF by itself does not select which repeat units react, generate a balanced
2D crosslinked network, insert and relax crosslinkers, neutralize the membrane,
or perform xpoly's piercing/geometry/connectivity acceptance loop.  Conversely,
xpoly's current OPLS-AA/Foyer/GROMACS mapping is less general than SMIRNOFF
direct chemical perception and its current prebuild-and-replace chemistry has
a narrower reaction scope.  Parameter coverage in either framework is not
equivalent to validation for a novel polymer junction.

The strongest future architecture is complementary: retain xpoly as the
chemistry-state, network-building, cleanup, and audit mainline, and add an
optional OpenFF/Sage backend that receives the complete reacted graph, accepts
audited user/QM charges where appropriate, labels every interaction, and
exports through Interchange.  OpenFF BespokeFit can be evaluated for novel
junction torsions.  The existing OPLS-AA backend should remain available for
controlled same-structure comparisons.  A future CLI could expose
`--force-field-backend gromacs-oplsaa|openff-sage` while applying the same xpoly
network and final-QC gates to both.

Primary references consulted: OpenFF ecosystem modelling documentation,
SMIRNOFF/OpenFF force-field documentation, OpenFF Toolkit topology API,
OpenFF Interchange documentation, and OpenFF BespokeFit theory documentation.

Follow-up decision: OpenFF should become an important optional xpoly backend,
but it should be introduced incrementally and must not destabilize or silently
mix with the accepted OPLS-AA mainline.  The backend boundary should be:

```text
xpoly chemical input/state/reaction/network/coordinates
    -> complete reacted chemical graph with atom provenance and audited charges
    -> selected force-field backend
       - gromacs-oplsaa: current RTP/HDB/specbond/topology path
       - openff-sage: SMIRNOFF assignment plus Interchange export
    -> common xpoly cleanup and final QC
```

Each backend must own its complete functional-form contract, including atom or
SMIRKS assignments, bonded terms, impropers, nonbonded combination rule,
electrostatic and LJ 1-4 scaling, constraints, and engine export.  OpenFF terms
must not be inserted piecemeal into an OPLS-AA topology without a separate,
explicit mixed-force-field design and validation.  xpoly's constrained RESP
charges should be transferable to an OpenFF molecular graph only through an
audited atom mapping, with exact charge and equivalence checks before export.

The OpenFF implementation should begin as a non-production probe in a new
module/output directory.  Recommended progression is PE direct C-C, PS-DVB,
PMMA-EGDMA, and PAM-MBAA before the imidazolium/polyether junction.  Required
gates include complete and unique SMIRNOFF labeling, parameter-specificity and
provenance reports, exact charge conservation, complete reacted-junction
coverage, OpenMM-versus-exported-GROMACS single-point energy agreement, topology
round-trip checks, and the unchanged xpoly geometry/connectivity QC.  Generic
fallback parameter matches should remain visible and should not automatically
be classified as production quality.  OpenFF BespokeFit should be considered
for junction torsions only after the general-force-field assignment has been
audited against QM.

### 2026-08-23: Size of the clear-CRU crosslinked-polymer application space

The relevant chemical space cannot be represented by one authoritative finite
count because backbone sequence, crosslinker identity/functionality, conversion,
charge state, stereochemistry, and formulation form an open combinatorial set.
The useful unit for xpoly is a distinct pre-existing polymer-backbone /
crosslink-product family, not a commercial formulation and not merely a named
polymer.

The project's existing literature registry contains 44 broad crosslinked-system
classes, including both clear-CRU chain systems and out-of-scope monomer-cured
thermosets. A conservative re-screening identifies at least 20 distinct
pre-existing backbone/CRU families and at least 35 named backbone-crosslinker or
backbone-crosslink-product pairs. Roughly 12-15 pairs appear compatible with the
current localized product-state architecture directly or after modest chemistry
and force-field extensions. These are lower bounds rather than exhaustive
market totals.

Important addressable families include PS-DVB and styrene/VBC hypercrosslinked
polymers; PMMA/PHEMA with EGDMA/TEGDMA; PAAm, PNIPAM, PVP, and PAA with MBAA or
diepoxide linkers; PVA with glutaraldehyde, diacids, or epichlorohydrin;
poly(vinylpyridine)/poly(vinylimidazole) systems with bifunctional alkyl,
epoxide, or polyether linkers; crosslinked PBI/PPO/polysulfone/PAEK membranes;
chitosan with aldehyde/diepoxide/genipin linkers; and, after new element/reaction
support, sulfur-cured rubbers, silane-crosslinked PE, and PDMS networks.

This breadth supports a real modelling need, but xpoly should be scoped
precisely as an auditable all-atom builder for covalently crosslinked polymers
with explicit CRU/CU sequences and user-defined localized product states. The
benchmark strategy should maximize orthogonal reaction chemistry rather than
raw system count. A dedicated landscape and benchmark recommendation was
written to `docs/clear_cru_crosslink_landscape_20260823.md`.

### 2026-08-24: Prompt design for a broader ChatGPT literature search

The next literature search should use a strict, reproducible scope rather than
asking only for examples of crosslinked polymers. The primary target is a
pre-existing linear or branched polymer with an explicit CRU/CU description,
an identifiable chemical crosslinker or defined bridge-forming reagent, and a
chemically describable post-reaction local product state. Simultaneous
crosslinking copolymerization may be retained as a separate category when its
reacted repeat/linker state is unambiguous. Thermosets built directly from
multifunctional monomers, coordination-only networks, physically crosslinked
gels, and dynamic covalent networks should be reported separately rather than
inflating the current xpoly-addressable count.

The ChatGPT search request should cover polymer resins, hydrogels, elastomers,
ion-exchange/proton-exchange membranes, coatings, porous polymers, biomedical
polymers, cable materials, adhesives, and polymer electrolytes. For each unique
polymer-crosslinker pair it should report the polymer and CRU/CU, crosslinker,
reaction sites, post-reaction bridge/product, byproducts, charge/protonation,
experimental and computational references, construction method, force field,
and fit to xpoly's current product-state mode. It must distinguish a polymer
family from a formulation, deduplicate repeated review examples, verify DOI
links, prefer primary peer-reviewed sources, expose uncertainty, and avoid
inventing SMILES or reaction products when the source is ambiguous.

The search should be performed in staged batches by application sector, then
merged into a deduplicated evidence table. Required quantitative outputs are a
strict count of clear-CRU + discrete-crosslinker pairs, a broader count that
also includes direct bridges/cure systems, counts by application and reaction
class, and a ranked list of new xpoly benchmarks chosen for orthogonal
chemistry rather than similarity to already tested systems. A reusable master
prompt and continuation prompt were provided to the user in this discussion.

### 2026-08-24: Reissued external-input contract for the pyridine 181/271/361 series

The user requested the original pyridine-series chemistry for an external run.
This must not be confused with the later imidazole-series replacement. The
ordinary neutral heteroaromatic CU is the six-membered vinylpyridine-like
`[*]C(c1ccncc1)C[*]`, and the zwitterionic CU is
`[*]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]`. The branch state is
`[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`; the bifunctional polyether linker is
`[*:1]CC(O)OCCOCCOCCOCCOCCOCCOC(O)C[*:2]`; the retained crosslinked product
charge is +2.

Each CRU contains 10 ordered CUs. System181 has one zwitterionic CU, eight
neutral pyridine CUs, and one styrene CU, with branch indices 1-8. System271
has two, seven, and one respectively, with branch indices 2-8. System361 has
three, six, and one respectively, with branch indices 3-8. All per-CU charges
are zero, all RESP caps are `[C[*]]`, and physical chain caps are H. The
validated membrane-scale contract is 10 chains, 150 CUs per chain (15 CRUs per
chain), 120 crosslinkers, and 240 chloride counterions. Chemistry-package input
and membrane-scale construction remain separate CLI layers.

### 2026-08-24: External-shell xpoly installation and invocation

The existing `.conda_xpoly` environment was verified with Python 3.11.15,
RDKit 2026.03.4, and Foyer 1.1.0. The source package was installed in editable
mode using `python -m pip install --no-build-isolation -e .`; build isolation
was intentionally disabled because the first attempt tried to download
setuptools through an unavailable proxy even though the local build backend
was already present. The `xpoly-mainline` console entry point now works from
`/tmp`, proving that external-shell use no longer depends on being inside the
source directory.

The external runtime has three layers: activate `.conda_xpoly` for the Python
CLI; load the GROMACS module; and pass absolute executables from
`.conda_lammps_cpu/bin/lmp`, `.conda_lammps_cpu/bin/mpiexec`, and the ORCA 6.1.1
installation. Chemistry input, expensive CU-state RESP/typing/force-field
stages, and `dry2d-build` remain explicit separate commands. For the pyridine
series, the membrane arguments are `--chains 10 --cus-per-chain 150
--crosslinks 120`; 150 is the total CU count per chain, equivalent to 15 of the
ordered 10-CU CRUs. A complete external-shell guide was written to
`docs/external_cli_quickstart_20260824.md`.

### 2026-08-24: How the imidazole-series missing force-field data were resolved

The final imidazole 181/271/361 force field did not install LigParGen or ACPYPE
parameters as production data. Both tools were used as independently generated
complete comparison candidates. LigParGen produced an OPLS/BOSS-style +1
endpoint model with 18 target-center proper occurrences and 63 1-4 pairs, but
its relaxed GROMACS profiles gave R-squared values of approximately -1.01,
-15.93, and -6.42 for the XINA-CT, CT-CO, and CO-OH scans. ACPYPE/GAFF2 also
produced a complete topology; both native AM1-BCC and xpoly-constrained-RESP
charge variants failed the same profile gates. The user-charge ACPYPE path was
nevertheless verified to preserve the intended +1 charge to within rounding.
These results demonstrate non-transferability for this junction, not a general
defect in either program.

The accepted solution retained native GROMACS OPLS-AA terms for the neutral
polymer/polyether background, installed an audited CL&P-derived ionic layer for
the imidazolium/sulfonate environments, and retained xpoly's constrained RESP
charges instead of CL&P stock charges. The genuinely absent reacted-junction
terms were derived from ORCA relaxed scans. The XINA-CT-CO angle was fitted to
112.7436 degrees and 734.3701 kJ mol-1 rad-2. Three lower-dimensional effective
central-bond torsion models were fitted for XINA-CT, CT-CO, and CO-OH, using
three GROMACS function-9 periodic terms per central bond while retaining the
native OPLS-AA/CL&P bonded, nonbonded, standard 1-4 background. Ridge
regularization, interleaved-angle cross-validation, iterative GROMACS relaxed
profile comparison, residual limits, and force-constant limits selected
iteration 11. Its R-squared values were 0.915655, 0.984782, and 0.994893.

A separate neutral-polymer HC-CT-CT-NA missing torsion was fitted with the same
one-effective-potential-per-central-bond policy. Iteration 5 passed with
R-squared 0.976198 and cross-validation R-squared 0.948017. Graph-aware
projection then removed only the unresolved proper occurrences represented by
the accepted models, installed the fitted function-9 terms and angle on both
symmetric junctions and in every split polymer-chain ITP, preserved native
terms and generated 1-4 pairs, and reran `grompp`. The real system181 smoke
topology then had zero missing bonded parameters. The authoritative parameter
and fit evidence is stored in
`runs/imidazole_series_dry2d_20260821/comparison/qm_bonded_parameterization/`
and each generated force field contains
`effective_central_bond_parameters.json` plus
`clp_ionic_parameter_layer_audit.json`.

### 2026-08-24: External system181 input with an adipate-containing linker

An external `xpoly-mainline copolymer-input` run successfully parsed the ten
system181 CUs, branching indices 1--8, ten methyl RESP caps, and the new linker
`[*:1]CC(O)OCCOCCOC(=O)CCCC(=O)OCCOCCOC(O)C[*:2]`. The resulting
`passed=True` means that input normalization and CU-state/RESP-model planning
succeeded; it does not mean that atom typing, RESP calculation, bonded
parameter assignment, topology generation, or membrane construction passed.
The summary explicitly reports `foyer_requested=false` and
`atom_typing_complete=false`.

The command omitted `--crosslinker-charge 2`, so the CLI defaulted the retained
`branch_A + linker + branch_B` product target to zero. This is chemically
inconsistent: the generated branch RESP graph contains two positively charged
nitrogen atoms and has formal charge +2, while the generated ORCA input uses
`* xyzfile 0 1` and the RESP constraint target is zero. The existing
`run_xpoly/181` package must therefore be treated only as an input-parsing
diagnostic. A corrected run must explicitly include `--crosslinker-charge 2`
and should use a new name/output directory rather than overwriting that audit.

This adipate-containing diester linker is also not the historical system181
polyether linker. Its central ester/carbonyl environments add new atom types,
impropers, angles, and proper torsions. Historical endpoint parameters may be
considered as local analogues only after an explicit graph/environment audit;
the new complete crosslinked product requires its own constrained RESP,
Foyer/type mapping, bonded-parameter provenance, and completeness checks.

### 2026-08-25: Corrected system181-adipate charge input

The external input was rerun under the distinct name `181_ADIPATE` and output
directory `run_xpoly/181_adipate_q2`, now explicitly including
`--crosslinker-charge 2`. The complete charge chain was checked rather than
relying only on the CLI `passed=True` message: the normalized retained-product
target is +2, the generated crosslinked RESP graph has formal charge +2, the
crosslinked RESP constraint is +2, and the ORCA input uses
`* xyzfile 2 1 branch_state_003_resp.xyz`. Ordinary CU-state targets remain
zero. Input normalization and RESP-model planning are therefore internally
consistent for the new linker.

This command did not request Foyer (`foyer_requested=false`) and the package
still reports `atom_typing_complete=false`. Consequently it is a valid
chemistry/RESP-model input package, not yet a completed parameter package.
The new adipate-containing linker must next pass its own atom typing,
constrained RESP calculation, exact GROMACS type/class mapping, bonded and
improper provenance audit, and parameter-completeness gates before topology or
membrane construction.

### 2026-08-25: Partial Foyer typing and audited pyridinium fallback

The first external CU-state typing run printed `accepted=True` for the context
construction plan but also `projected_atoms=798 missing_types=798`. This was not
798 genuinely unsupported chemical environments. Foyer 1.1.0 stopped the
whole-molecule `Forcefield.apply()` at the first unsupported positively charged
pyridinium-ring atom. The xpoly diagnostic path also used obsolete Foyer API
attributes, so it failed to preserve the uniquely matched types for all other
atoms. Direct rule iteration showed that the 512-atom ordinary model had only
12 unresolved atoms and each inspected 1081-atom crosslinked-neighborhood model
had only 32; all were charged-pyridinium C/N atoms.

The diagnostic path was updated for the Foyer 1.1.0
`AtomTypingRulesProvider`/`TopologyGraph` API. When full Foyer application is
incomplete, xpoly now retains atoms having exactly one active SMARTS type and
audits the unresolved/ambiguous atoms separately. The typing plan acceptance
gate was also corrected: with `--run-foyer`, `accepted` now requires a complete
final projection rather than only successful context-model construction. A
rerun without any reference fallback consequently reported the truthful result
`accepted=False`, with 758 assigned and 40 missing projected atom types.

The command was then rerun with the validated pyridine-state RTP source
`20260702/10Q5.ff`. The final hybrid assignment is `accepted=True`, 798 projected
atoms and zero missing types: 758 assignments are unique Foyer matches and 40
are role-mapped reference assignments (32 from `2C5.rtp`, four from `1S5.rtp`,
and four from `1R5.rtp`). Crucially, all 456 projected XLINK-context atoms for
the new adipate-containing diester linker remain Foyer assignments; no old
system181 linker rule or RTP type was applied to them. The projection audit is
production-ready at the atom-typing stage, while bonded-parameter provenance
and completeness remain later gates. The full Python test suite passes 134/134
after these changes.

The failure therefore had three distinct layers. Chemically, the bundled
Foyer OPLS-AA SMARTS did not cover several C/N roles in the positively charged
pyridinium rings. Operationally, Foyer's all-molecule `apply()` aborted on the
first such atom even though nearly all other atoms had unique rule matches.
Finally, xpoly's diagnostic used an obsolete private-API calling convention and
its plan-level `accepted` flag did not include projection completeness. The new
adipate linker was not the cause: its projected atoms were all Foyer-typed.

The apparent difference from the earlier successful system181 goal run is an
execution-path difference, not a regression in pyridinium chemistry. The
2026-08-14 audit proves that the earlier run supplied `20260702/10Q5.ff` as a
`system181_reference_rtp` source. It assigned ordinary and branch residue types
from `1S5/1R5/2R/2C5/3R/3E.rtp` and used a system181-specific GROMACS OPLS rule
for the historical linker. Thus that run never demonstrated pure Foyer coverage
of charged pyridinium. The external command initially omitted
`--reference-rtp-dir`, exposing Foyer's real coverage gap. The corrected new
run is more selective than the old one: 758 projected types, including every
new adipate-linker projection, come from Foyer, and only the 40 known charged
pyridinium roles come from the audited RTP source.

### 2026-08-25: Portability requirement for curated chemistry layers

The user correctly identified that a clean xpoly installation on another
machine cannot currently reproduce the pyridinium benchmark without access to
the workspace-local `20260702/10Q5.ff`. The present Python package contains no
installed parameter-data resources, and the fallback RTPs refer to custom
`1S5_*`/`2C5_*` atom types whose nonbonded and bonded definitions are also
required. Copying RTP files alone would therefore be incomplete and unsafe.

The production design should replace absolute historical paths with versioned,
installable chemistry layers. Each layer must contain graph/state recognition,
atom-role-to-type mappings, every required GROMACS atom-type/class and bonded
parameter row, provenance/licence/source hashes, and applicability tests. RESP
charges remain newly calculated and must not be copied from the layer. The
resolution order should be: unique Foyer assignment, exact built-in curated
layer, explicit user-supplied layer, then a hard auditable failure. Unknown
chemistry must never receive a silent nearest-analogue assignment. A wheel or
fresh-environment installation test must reproduce system181 without referring
to the development workspace before this chemistry can be called portable.

The desired user-facing behavior is therefore that xpoly's generated
OPLS-AA/Foyer overlay recognizes pyridinium directly. Inspection of the current
Foyer XML shows native definitions only for neutral pyridine (`opls_520` through
`opls_526`) and no pyridinium definitions. xpoly should not edit the installed
upstream XML in place. It should compose a versioned overlay containing narrow,
charge- and ring-aware SMARTS for the distinct pyridinium N/C/H roles, map those
roles to portable xpoly/GROMACS type names, and install all corresponding
nonbonded and bonded rows from an audited source. Neutral pyridine must continue
to match the native types, and arbitrary charged aromatic rings must not be
captured by an over-broad rule. Merely making Foyer return a type without
shipping and validating that type's complete parameter set would not solve the
portability problem.

The apparently different imidazole-series behavior is explained by chemistry
and by prior xpoly development. Those systems contain five-membered imidazole/
imidazolium rings with two nitrogens, not six-membered pyridine/pyridinium rings
with one nitrogen. xpoly had already added audited SMARTS for the imidazole
roles corresponding to `opls_557` through `opls_565` (including a terminal-CU
context alias). After graph recognition, positively charged imidazolium atoms
were remapped to the CL&P-derived `xpoly_clp_na`, `xpoly_clp_cr`, and
`xpoly_clp_cw` types, and the matching external nonbonded/bonded layer was
installed. The accepted system181 imidazole audit records 58 such ionic-layer
assignments. Therefore that success is the precedent for what must now be built
for pyridinium; it is not evidence that the existing imidazolium rules already
cover pyridinium.

### 2026-08-25: Feasibility of a portable pyridinium chemistry layer

A portable pyridinium layer is feasible without inventing the ring force field
from scratch. CL&P III explicitly parameterized imidazolium, pyridinium, and
phosphonium cations (J. Phys. Chem. B 2006, DOI `10.1021/jp063901o`). The
official MIT-licensed Padua Group `clandp` repository contains `c4pyri.zmat` and
GROMACS `bpy*` topologies for N-butylpyridinium salts; the repository identifies
these as refined pyridinium topologies and cites DOI `10.1021/jp5054875` for the
transport refinement. These are stronger primary sources than treating the
historical 10Q5 residue-specific names as the portable definition.

The proposed layer should use narrow graph-aware SMARTS to distinguish neutral
pyridine from N-substituted pyridinium and its ring positions, map the matched
roles to canonical xpoly pyridinium types/classes, install the CL&P-derived LJ
and ring/N-alkyl bonded terms, and retain xpoly constrained RESP charges. The
local N+-alkyl pyridinium environment can be transferred only where the graph
matches the source. Terms extending into the reacted
`N+-CH2-CH(OH)-O-...` junction require a separate analogue/QM audit, because a
standard N-butylpyridinium topology does not by itself validate those new
torsions. Historical 10Q5 rows should be used as regression evidence and
cross-checked numerically against the primary CL&P source, not treated as the
unexplained source of truth. Required tests include neutral pyridine,
N-methyl/N-butylpyridinium, the zwitterionic pyridinium-sulfonate CU, the
crosslinked branch state, negative charged-aromatic controls, complete GROMACS
parameter resolution, and reproduction from a clean installed wheel.

### 2026-08-25: Integrated official CL&P III pyridinium parameter layer

The portable pyridinium layer has now been implemented. The official Padua
Group CL&P repository was pinned at commit
`3107c0d6158daf97c90ce418840b1b4874f5af98`. Its MIT license, `il.ff`,
`c4pyri.zmat`, and the official GROMACS N-butylpyridinium/chloride example files
were bundled as package data with expected SHA-256 hashes and a `SOURCE.json`
policy record. A wheel build includes all of these files, and a clean virtual
environment installation reproduces all five source hashes without access to
`20260702/10Q5.ff` RTP files.

Graph provenance now records positive-aromatic-ring size, ring nitrogen count,
and ring membership. The pyridinium layer activates only for a positively
charged six-membered aromatic ring containing one nitrogen. It assigns
`xpoly_clp_pyn` to N+, `xpoly_clp_pyca` to ring carbon, and
`xpoly_clp_pyha` to ring hydrogen. Neutral pyridine remains under native Foyer
OPLS-AA types `opls_520`-`opls_526`; five-membered imidazolium remains under the
existing CL&P imidazolium path. This avoids using a broad positive-aromatic-ring
rule that could confuse different ionic heterocycles.

The new pyridinium N uses the unambiguous bonded class `XPYN`, while ring C/H
retain the CL&P/OPLS `CA` and `HA` classes because their LJ parameters are
identical. Exact CL&P III `CA-NA`, `NA-CT`, angle, and OPLS Fourier torsion rows
are installed with `NA` translated to `XPYN`. This avoids collision with the
historical 10Q5 `CA-NA` row, whose `NA` class also represents other chemistry
and whose equilibrium value is not the CL&P III pyridinium value. The installer
was also corrected to emit bonded rows only for active external classes; the
first GROMACS probe exposed that writing inactive imidazolium rows caused an
unknown `XICR` class error in pyridinium-only packages.

CL&P stock charges remain metadata only. Generated RTP residues retain xpoly's
constrained RESP values, including the explicit crosslinked-product net charge.
No automatic 0.8 scaling is applied. The ordinary aromatic planarity macro
`improper_Z_CA_X_Y` remains graph assigned: its phase 180 degrees, force
constant 4.6024 kJ/mol, and multiplicity 2 are energy-equivalent to the CL&P III
OPLS `F2=9.2048 kJ/mol` out-of-plane term. CL&P improper rows are deliberately
not inserted as generic proper dihedral types.

The no-reference-RTP `181_ADIPATE` regression now projects all 798 atoms with
zero missing types: 690 native Foyer OPLS-AA assignments and 108 CL&P-layer
assignments. The latter comprise 100 pyridinium-ring atoms and eight
alkylsulfonate atoms. The force-field mapping audit reports five active external
types and zero unresolved mappings. An N-alkylpyridinium parser probe passes
GROMACS 2024.4 `grompp`, which reports generated 1-4 interactions with
`fudge=0.5`. The Python suite passes 137/137. The complete copied
`181_ADIPATE` force-field package is still correctly stopped by the independent
RESP stage gate because that copied input package lacks completed CU/state RESP
rows for 21 residue states; this gate was not bypassed.

CL&P III is a defensible source for pyridinium equilibrium structure and
thermodynamics. The original work derived geometry, force constants, torsional
profiles, and charge distributions from ab initio calculations, and validated
against crystal structures and liquid densities. It was explicitly developed
within the OPLS-AA framework. The official GROMACS files use `nbfunc=1`,
combination rule 3, generated pairs, `fudgeLJ=0.5`, and `fudgeQQ=0.5`, matching
GROMACS OPLS-AA. This establishes functional-form compatibility, not blanket
transferability across a new covalent junction.

The method is extensively used: the University of Lisbon record currently
reports 534 Scopus citations for CL&P III, and force-field reviews describe
CL&P as one of the most widely used transferable ionic-liquid force fields.
Its main known limitation is that it is a non-polarizable fixed-charge model.
It is generally much stronger for equilibrium structure and density than for
transport dynamics; unscaled integer-ion models can overbind and predict
diffusion too slowly, viscosity too high, and conductivity too low. Charge
scaling or polarizable CL&Pol may be appropriate for a separately validated
transport study, but such choices must not be silently mixed into xpoly's RESP
workflow.

The 2025 PBBNB+Br- membrane study provides a genuine published example of a
covalently tethered CL&P ionic group in an otherwise OPLS-AA polymer topology.
It supports the mixed-region strategy but does not publish enough cross-boundary
bonded detail to validate xpoly's reacted
`pyridinium-N+-CH2-CH(OH)-O-polyether` junction by copying it. Therefore the
current policy remains: remote polymer OPLS-AA, validated ionic moieties CL&P,
whole reacted-model constrained RESP charges, and a separate provenance/QM
gate for junction torsions.

Sources:

- CL&P III: https://doi.org/10.1021/jp063901o
- CL&P review: https://doi.org/10.1007/s00214-012-1129-7
- Official parameter repository: https://github.com/paduagroup/clandp
- Covalent mixed OPLS-AA/CL&P membrane example:
  https://doi.org/10.1038/s41467-024-55621-z
- Fixed-charge dynamics limitations:
  https://doi.org/10.1021/acs.chemrev.8b00763

### 2026-08-25: Restarting the external CLI workflow step by step

The user will restart from the Conda `base` environment and enter the xpoly
workflow one stage at a time. Each command should be checked before proceeding,
instead of submitting the complete chemistry, typing, RESP, force-field,
topology, membrane-build, and cleanup chain at once. The first stage is to
activate the existing `.conda_xpoly` environment and verify that the installed
`xpoly-mainline` executable resolves to the intended environment.

The first restarted chemistry package is the `181_ADIPATE` pyridinium system.
The `copolymer-input` stage only normalizes and audits its ten ordered CUs,
eight allowed branching indices, post-reaction branching residue, adipate-
containing crosslinker, caps, and charge constraints. Foyer, ORCA, GROMACS, and
membrane construction remain separate later commands. A new output directory
must be used so the prior `181_adipate_q2` package and CL&P validation evidence
remain untouched.

The user completed the restarted `copolymer-input` command successfully. The
next stage is `copolymer-cu-state-typing --run-foyer`, deliberately without
`--reference-rtp-dir`. Acceptance requires all 798 projected atoms to be typed
with zero missing types using native Foyer OPLS-AA plus the installed xpoly
CL&P pyridinium/alkylsulfonate layers.

The newly written package was then checked directly rather than inferred from
the shell returning. `copolymer_input_package_summary.json` reports
`passed=true`, `chemical_input_accepted=true`, and `ordered_cu_count=10`.
`chemical_input_audit.json` confirms branching indices 1-8, ten zero-charge
CUs, the intended adipate-containing crosslinker, H start/end caps, ten methyl
RESP caps, and crosslinked-product target charge `+2`. The first restarted
`copolymer-input` stage is therefore accepted.

The user subsequently completed the no-reference-RTP
`copolymer-cu-state-typing --run-foyer` stage for
`run_xpoly/181_adipate_clp_20260825`. Direct inspection of the generated audit
files confirms that the typing plan was accepted and all 798 target atoms were
projected with `missing_atom_type_count=0`. Of these assignments, 690 came
from native Foyer OPLS-AA typing and 108 came from the graph-gated CL&P ionic
parameter layer. The latter comprise 10 pyridinium N (`xpoly_clp_pyn`), 50
pyridinium ring C (`xpoly_clp_pyca`), 40 corresponding ring H
(`xpoly_clp_pyha`), 2 sulfonate S (`xpoly_clp_so`), and 6 sulfonate O
(`xpoly_clp_os3`). Neutral pyridine nitrogens remain native Foyer `opls_520`,
showing that neutral and cationic ring states were not conflated. No historical
RTP reference fallback or chemical-analogue assignment was used.

The individual Foyer whole-model audit files still report `success=false`
because Foyer's all-or-nothing `apply()` encounters the ionic environments it
does not natively cover. This is expected in the layered design: xpoly retains
Foyer's uniquely assigned native OPLS-AA atoms, applies CL&P only to validated
state-specific ionic environments, and gates acceptance on the final projected
table. The final projection and CL&P layer audits, rather than the individual
whole-model Foyer return code, establish that this stage succeeded.

The next external CLI stage is the actual CU/state RESP calculation. This
package contains four accepted RESP models: three ordinary CU-state models and
one 103-atom crosslinked branch-product model with retained target charge `+2`.
The recommended launch uses four concurrent ORCA jobs with eight processes per
job (`--max-parallel 4 --nprocs-override 8`), for a maximum of 32 logical CPU
cores. The ORCA executable currently resolves to
`/home/terry/Desktop/Software/ORCA_611_geoa/orca`.

Direct inspection of all four generated ORCA inputs confirms that this run
uses `B3LYP/6-311G(d,p)` with `Opt Freq RESP`, `SMD(water)`, and `TightSCF`.
Thus it is still using the larger `6-311G(d,p)` basis, not the previously
discussed possible future cost-saving choice `6-31G(d,p)`.

The first four-job RESP execution did not remain active indefinitely. Process
and output inspection showed that three models terminated normally:
`cu_state_001_resp` and `cu_state_002_resp` each took about 14 minutes, while
the 103-atom `branch_state_003_resp` took about 6 h 32 min. The remaining
42-atom `cu_state_000_resp` completed geometry optimization and generated raw
RESP files, but its output was abruptly truncated during the analytic-frequency
CPSCF geometric-response calculation and contains no normal ORCA termination.
There is no surviving ORCA or xpoly process. Because the file ends in the
middle of an output line without an ORCA error message, this is consistent
with an external interruption or transient resource-pressure failure during
the original four-job/32-core run, rather than a chemistry convergence error.
The strict workflow should rerun only `cu_state_000_resp`, serially at the job
level, while retaining the three completed outputs.

The user noted that `branch_state_003_resp` is intrinsically large. Its model
contains 103 atoms (`C35H56N2O10`): two reacted branch-CU states, the complete
adipate/polyether crosslinker, and four methyl RESP caps. Of these, 87 atoms
belong to the retained crosslinked product and 16 atoms are RESP-cap atoms.
This is already the local CU/state model rather than a whole-CRU-neighborhood
RESP model, so most of its remaining size is chemically required by the
chosen crosslinker. At `B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)`, especially
the analytic frequency calculation, a multi-hour runtime is expected.

For future large branch-product models, `6-31G(d,p)` is considered reasonable
for geometry optimization and minimum verification, but it must not be assumed
to reproduce the current `6-311G(d,p)` RESP charges without validation. A more
defensible cost-saving protocol is `B3LYP/6-31G(d,p) Opt Freq SMD(water)`
followed by a separate `B3LYP/6-311G(d,p) RESP SMD(water)` single-point ESP/RESP
calculation on the optimized geometry. Before making that the default, xpoly
should compare the two protocols on representative ordinary, ionic/zwitterionic,
and crosslinked states, including constrained charges, geometry, ESP agreement,
and frequency-gate outcomes. Basis-set choice is only one uncertainty for the
large flexible linker; conformational dependence can be equally or more
important.

### 2026-08-25: Gas-phase versus continuum-solvent RESP

The user correctly noted that conventional RESP charge derivation normally
fits a gas-phase molecular electrostatic potential. The canonical AMBER/GAFF
reference protocol is associated with gas-phase `HF/6-31G*` RESP, whereas the
current xpoly inputs use a custom `B3LYP/6-311G(d,p) SMD(water)` RESP protocol
inherited from the earlier `1R.gjf` methodological reference. These protocols
must not be described as interchangeable. OPLS-AA itself also does not define
a universal RESP protocol: native OPLS charges were commonly optimized against
condensed-phase properties, while LigParGen commonly uses scaled CM1A/CM1A-LBCC
charges.

Removing `SMD(water)` is therefore defensible if xpoly chooses to follow a
conventional gas-phase RESP policy, but all residue states in one transferable
charge set must use the same declared protocol. Existing solvent-RESP charges
must not be mixed silently with newly generated gas-phase RESP charges. Ionic
and zwitterionic states need a special validation gate because gas-phase
optimization may favor intramolecular ion pairing or conformations unlike the
condensed membrane, while continuum-solvent ESP may overpolarize charges for a
fixed-charge model. The current solvent calculation should be retained as an
audited benchmark. Before changing the production default, representative
neutral, zwitterionic, and `+2` crosslinked models should compare gas-phase and
SMD-derived constrained charges and downstream condensed-phase observables.

The relative cost of B3LYP and HF was clarified. DFT is commonly taught as
cheaper than correlated post-HF methods such as MP2 or CCSD, but hybrid B3LYP
is not intrinsically cheaper than HF at the same basis and accuracy settings.
B3LYP adds numerical exchange-correlation quadrature while retaining a
fraction of exact HF exchange; ORCA's RIJCOSX implementation and system details
can change the exact ratio. For the contemplated protocol change, the dominant
speedup would come from the combined move from `B3LYP/6-311G(d,p)+SMD` to
`HF/6-31G(d)` in gas phase, especially for analytic frequencies. The completed
103-atom branch model has 1182 basis functions at the current level, which
helps explain its multi-hour frequency calculation. A small representative
benchmark should measure wall time rather than relying only on formal scaling.

The next planned modification is to redesign xpoly's ORCA protocol after the
current RESP run is collected. The design objective has two equally important
parts: exploit modern CPU capacity to improve on historical charge-fitting
levels where that is scientifically useful, while keeping total automated RESP
wall time practical for large crosslinked fragments. A higher-level electronic
structure calculation is not automatically a better fixed-charge force-field
charge model, because historical RESP and OPLS charge conventions include
implicit polarization and empirical compatibility choices.

The redesign should therefore separate conformer/geometry optimization,
minimum verification, and final ESP/RESP single-point levels rather than force
all three to use one expensive method. A representative benchmark should cover
one neutral ordinary CU, the ionic/zwitterionic CU, and the `+2` crosslinked
state. It should compare at least the current solvent-DFT protocol, canonical
gas-phase `HF/6-31G(d)` RESP, and one modern tiered protocol. Selection metrics
should include wall time, optimization and frequency success, ESP fit quality,
constrained/equivalent charge behavior, charge stability across conformers and
states, and downstream condensed-phase validation. Only after this audit
should one protocol become the new default; legacy and alternative protocols
must remain explicitly selectable and recorded in provenance files.

### 2026-08-25: Completed RESP result audit before protocol redesign

No ORCA or xpoly process remains. The rerun of `cu_state_000_resp` terminated
normally in 24 min 24 s, and all four models now have normal termination,
converged optimization, complete frequency analysis, present RESP tables, and
no negative or significant imaginary frequencies. The xpoly fit audit reports
`success=true`, zero missing models/atoms, and a maximum final constraint
residual of `3.55e-15 e`. The retained ordinary states sum to zero and the
87-atom crosslinked product sums to exactly `+2.000000000 e`; three-decimal
rounding preserves these target totals.

The charge magnitudes show no immediate numerical explosion. The largest
rounded values occur on chemically strongly polarized sites: sulfonate S/O are
`+1.292/-0.786 e`, and representative linker carbonyl C/O values reach
`+0.866/-0.735 e`. Nevertheless, successful arithmetic gates do not by
themselves establish a production-quality RESP protocol.

Most importantly, ORCA explicitly reports `Equivalent atom charge constraint
= FALSE`. The current code parses the unconstrained ORCA RESP table and then
uses a minimum-L2 pseudoinverse projection to enforce graph-equivalence,
retained-fragment charge, and whole-model charge. This guarantees the requested
equalities but does not re-minimize the ESP/RESP objective under those
constraints, so it is not mathematically identical to a genuinely constrained
RESP fit. The effect is modest for the ordinary models but material for the
large crosslinked model: its L2 adjustment is `0.5455 e` and its largest
single-atom adjustment is `0.2001 e`. The raw conformational asymmetry between
chemically equivalent halves is a further indication that a multi-conformer
fit should be evaluated.

ORCA 6.1's manual also states that its native RESP implementation uses a
regular CHELPG-style grid and is not necessarily equivalent to other RESP
software because grids and multilevel fitting procedures differ. Current ORCA
output confirms a 0.3-A grid, 2.8-A cutoff, COSMO radii, hyperbolic restraint,
and a single native fit. Thus the redesign discussion must cover not only
functional/basis/solvation, but also ESP grid definition, one-stage versus
two-stage RESP, and a backend capable of fitting the ESP with net-charge and
atom-equivalence constraints inside the objective. Multiwfn or another
auditable constrained RESP backend should be evaluated before modifying code.

Finally, two terminal hydrogens are completed by copying the rounded charge of
local equivalent hydrogens and balancing the bonded carbon (`-0.009 e` for the
start and `-0.021 e` for the end). This is small, explicit, and charge
preserving, but not a direct ORCA result from dedicated terminal-state models.
Whether to retain this approximation or calculate explicit start/end RESP
models should be part of the protocol decision.

A smaller audit-metadata defect was also found: the 120 merged branch charge
rows (15 atoms for each of `CU1_BRANCH` through `CU8_BRANCH`) have valid atom
IDs and charges but an empty `element` column. This does not mean that charge
or atom typing is missing, but a production provenance table should recover
the element from the A/B source nodes or the atom-type projection. It is
recorded for later correction and no code was changed during this discussion.

The user clarified that the minimum-L2 post-RESP constraint projection is not
an accidental workaround discovered in this audit; it is an earlier deliberate
xpoly design. This correction is important. The method was chosen because it
is deterministic, non-interactive, general across generated chemical graphs,
preserves the raw ORCA RESP table, minimizes the Euclidean perturbation to that
table, and enforces graph-derived atom equivalence plus fragment/model charge
constraints exactly with a complete audit trail. Its correct method name is
`ORCA native RESP + deterministic exact-constraint projection`.

The distinction from a constrained refit remains a characterization and
possible future benchmark, not evidence that the current design failed. The
current method solves `min ||q-q_ORCA||^2` subject to `Aq=b`; a fully constrained
RESP backend would instead minimize the ESP-plus-restraint objective itself
subject to `Aq=b`. The existing projected result remains accepted under the
declared xpoly protocol. Any Multiwfn or other constrained-fit implementation
should be evaluated as an optional alternative against this reproducible
baseline rather than silently replacing it.

A corrected, standalone RESP assessment report was generated at
`run_xpoly/181_adipate_clp_20260825/RESP_CHARGE_EVALUATION_REPORT_20260825.md`.
It records the current method as the deliberate `ORCA native RESP +
deterministic exact-constraint projection` protocol, accepts the completed
charges for downstream xpoly force-field generation, and separates nonblocking
future method comparisons from actual run failures. The report includes exact
ORCA timings, frequency gates, retained/rounded charge totals, projection
adjustments, chemically notable charge magnitudes, terminal-H completion,
audit metadata caveats, and links to the primary JSON/CSV evidence.

### 2026-08-25: Decisions for the next ORCA/RESP protocol revision

The user fixed the following design decisions before any code modification.

1. Multiwfn must be avoided in the automated xpoly workflow because its
   interactive interface is fragile for a general, unattended CLI pipeline.
   This was an original reason for selecting ORCA native RESP followed by
   deterministic xpoly post-processing. Multiwfn is no longer a planned
   default dependency or near-term replacement backend.
2. Future xpoly RESP calculations will use gas-phase molecular calculations
   without `SMD`, CPCM, or another implicit-solvent model. The completed
   `B3LYP/6-311G(d,p) SMD(water)` result remains an explicit legacy benchmark
   and must not be silently mixed with new gas-phase charge sets.
3. xpoly may choose the optimization, frequency, and final ESP/RESP electronic
   structure levels adaptively to balance modern computational accuracy with
   practical wall time. Method selection must remain explicit and audited.
4. Final charge fitting will retain the current method: ORCA native RESP plus
   graph-derived equivalence/net-charge constraints enforced by deterministic
   minimum-L2 exact-constraint projection, followed by equivalence-preserving
   three-decimal rounding.
5. Multi-conformer RESP is deferred because its current computational cost is
   too high for the automated workflow. It is not a completion requirement for
   the next revision.

The previously reported terminal-charge caveat refers specifically to the
difference between the artificial RESP boundary cap and the real chain end.
For this input, `resp_cap = C[*]` represents an artificial methyl cap used to
model a CU embedded in a chain, while `starting_cap = H` and `ending_cap = H`
are real atoms present at the two physical chain termini. A normal internal CU
has polymer bonds through both ports. A starting CU has no preceding CU and
therefore carries one additional terminal H; an ending CU analogously carries
one additional H at its right port.

The current compact run calculated `CH3-CU0-CH3`, `CH3-CU1-CH3`, and
`CH3-CU9-CH3` ordinary CU-state models, but did not run dedicated
`H-CU0-CH3` and `CH3-CU9-H` terminal-state QM models. To complete the final RTP
states, xpoly assigned the missing start H (`-0.009 e`) or end H (`-0.021 e`)
from hydrogens already present on the same local carbon and adjusted that
carbon by the opposite amount, preserving each terminal residue's zero net
charge. This is a small, deterministic, audited local approximation. A more
direct alternative is to restore the originally discussed dedicated start/end
RESP models; these would add only two relatively small QM jobs and would avoid
inferred terminal-H charges. No choice between these terminal treatments and
no implementation change was made in this discussion.

The history of the terminal RESP design was then reconstructed from the goal
files and implementation. The original July design explicitly required three
ordinary terminal/state models:
`starting_cap-CU-resp_cap`, `resp_cap-CU-resp_cap`, and
`resp_cap-CU-ending_cap`. The PE aromatic implementation also generated
separate `starting_residue_resp`, `normal_residue_resp`, and
`ending_residue_resp` artifacts.

On August 14, the user requested compact CU/state RESP models to avoid whole-CRU
or neighbor-CU models becoming prohibitively large. The intended core change
was to keep RESP local to the target CU. During implementation, this was
generalized further than the user explicitly requested: all ordinary states
were represented by `resp_cap-CU_state-resp_cap`, which removed dedicated
start/end models. The August 14 completion report itself recorded terminal
coverage as incomplete and listed either dedicated terminal models or an
explicit fallback policy as the remaining resolution. The implementation then
added terminal-H charge completion to close that coverage gap. Thus the
terminal-H inference was an implementation choice made after the compact-model
change, not an explicit user request to abandon dedicated terminal models.

The user now prefers restoring the original dedicated terminal treatment. The
intended correction should preserve compact CU/state RESP for internal CUs and
the compact branch/linker/branch model, while adding only:
`starting_cap-CU0-resp_cap` for the physical start state and
`resp_cap-CU_last-ending_cap` for the physical end state. It should remove the
need for inferred terminal-H charges in newly generated packages without
reintroducing whole-CRU or neighbor-CU RESP models. Existing historical runs
and the fallback implementation must remain untouched as regression evidence
until the change is implemented and validated. No code was changed during this
discussion.

### 2026-08-25: Proposed RESP-stage revision specification for user review

No code is to be changed until the user reviews this specification. The next
revision should adopt these fixed principles: no Multiwfn dependency; all new
RESP calculations in gas phase without implicit solvent; retain ORCA native
RESP plus deterministic minimum-L2 equivalence/net-charge projection and
equivalence-preserving three-decimal rounding; defer multi-conformer RESP; and
restore dedicated physical start/end capped QM models.

For an ordered multi-CU CRU, the production model set should contain one model
for every unique internal CU state keyed by canonical CU graph, directional
RESP caps, CU charge, and state; one dedicated start model using the real
`starting_cap` on CU0's left side and its directional RESP cap on the right;
one dedicated end model using the left directional RESP cap and the real
`ending_cap` on the last CU's right side; and one model for every unique
crosslinked branch/linker/branch product. Start/end retained regions include
the physical terminal cap and target the corresponding CU charge. Crosslinked
retained regions exclude only artificial RESP caps and target the user-declared
whole reacted-product charge. A/B branch equivalence is imposed only when the
two reacted branch graphs are chemically equivalent.

The current proposal for an adaptive gas-phase electronic-structure profile is
to separate geometry/frequency from the final RESP single point. Small models
may use `B3LYP/6-311G(d,p)` for optimization, frequency, and RESP. Large models
should use `B3LYP/6-31G(d,p)` for optimization/frequency and a gas-phase
`B3LYP/6-311G(d,p)` RESP single point on the optimized geometry. Exact size or
basis-function thresholds must be benchmarked and recorded rather than buried
as unexplained constants. Optional low-cost preoptimization may be used only
as an audited initialization step. No failure retry may silently add SMD/CPCM.

The strict gates should require normal termination, converged optimization,
completed frequency analysis, no significant imaginary mode under the declared
threshold, complete native ORCA RESP rows, complete graph-equivalence and charge
constraints, exact post-projection residual, complete retained-state coverage,
and three-decimal residue totals equal to their targets. Dedicated terminal
coverage is mandatory for new production packages. The old inferred-terminal-H
routine should remain only for historical regression or an explicit legacy
opt-in; it must not be silently selected.

Every output must record the method profile, gas-phase status, model graph and
caps, physical versus artificial retained atoms, charge/equivalence inputs,
raw ORCA charges, projection adjustments, rounded charges, frequency summary,
runtime/resources, and reuse provenance. Reuse is allowed only when graph,
directional caps, charge/state, and normalized chemistry protocol all match.
Existing solvent-based runs and frozen baselines remain untouched and are
classified as legacy comparison evidence rather than mixed into new gas-phase
packages.

### 2026-08-25: User-selected gas-phase basis-set ladder

The user selected the following gas-phase electronic-structure ladder after
external discussion. Interpreting the functional as the existing B3LYP unless
subsequently changed:

```text
neutral/cation:
  B3LYP/6-31G(d,p) Opt Freq
  -> B3LYP/6-311++G(d,p) RESP single point

anion or any model containing a localized formal negative center:
  B3LYP/6-31+G(d,p) Opt Freq
  -> B3LYP/6-311++G(d,p) RESP single point
```

All stages are gas phase; no SMD/CPCM fallback is permitted. Classification
must inspect atom-level formal charges, not only total molecular charge. Thus a
net-neutral zwitterion containing sulfonate, carboxylate, or another formally
negative center uses the anionic optimization/frequency route. A cationic model
without a negative center uses the neutral/cation route. The final
`6-311++G(d,p)` ESP/RESP level is common to all classes, preserving a uniform
charge-derivation level while limiting the expensive large basis to a single
point rather than a Hessian.

For system 181, dedicated `CU0_START` and `CU0_NORMAL` models contain the
zwitterionic sulfonate and therefore use `6-31+G(d,p)` for Opt/Freq. The shared
neutral pyridine CU1-CU8 model, normal/end styrene CU9 models, and the `+2`
branch/linker/branch model (which has no formal negative center) use
`6-31G(d,p)` for Opt/Freq. All six final ESP/RESP single points use
`6-311++G(d,p)`. The implementation must audit the classification reason,
formal-negative atom list, exact route lines, optimized-geometry handoff, SCF
convergence, and possible diffuse-basis linear-dependence warnings. No code was
changed during this discussion.

### 2026-08-26: Consolidated RESP revision scope before implementation

The user requested one final consolidated review before authorizing code
changes. The implementation scope is limited to RESP model generation, ORCA
Opt/Freq and RESP execution, constrained-charge collection, terminal-state
coverage, scheduling, provenance, and tests. It must not alter Foyer/CL&P atom
typing, GROMACS bonded-parameter mapping, membrane construction, cleanup, or
frozen historical workflows.

The consolidated policy is: all new calculations are gas phase; Multiwfn and
multi-conformer RESP are excluded; ORCA native RESP plus deterministic
minimum-L2 graph-equivalence/net-charge projection remains the fitting method;
dedicated start and end capped QM models are restored; and legacy inferred
terminal-H completion is disabled by default for new production packages.
Assuming the functional remains B3LYP, neutral/cation models use
`B3LYP/6-31G(d,p) Opt Freq`, while any model containing at least one formally
negative atom uses `B3LYP/6-31+G(d,p) Opt Freq`. Every class then uses a
gas-phase `B3LYP/6-311++G(d,p)` RESP single point on the optimized geometry.
Atom-level formal charge, rather than net molecular charge alone, controls the
diffuse-function route.

For system 181 this produces six unique jobs: dedicated `CU0_START`, normal
`CU0`, shared normal `CU1-CU8`, normal `CU9`, dedicated `CU9_END`, and the
`+2` branch/linker/branch product. CU0 start/normal models contain sulfonate and
therefore take the formal-negative route; the other ordinary/terminal models
and the `+2` product take the neutral/cation route. All six final RESP single
points use `6-311++G(d,p)`. Existing SMD results remain legacy comparison
evidence and cannot be reused into a gas-phase package.

The new strict gates must cover normal termination, optimization convergence,
frequency completion, significant-imaginary-frequency policy, complete RESP
rows, exact equivalence/net-charge projection, complete dedicated terminal
coverage, target-preserving three-decimal rounding, and complete method/runtime
provenance. Large jobs should be scheduled separately from parallel small jobs
to avoid resource-pressure failures. Retry logic may adjust convergence and
optimization controls but may not silently add solvent, change charge, skip
frequency analysis, or accept incomplete RESP. The only remaining assumption
for user review is that B3LYP is the intended functional in the basis-set
ladder; the user supplied basis levels but did not separately restate the
functional name.

### 2026-08-26: B3LYP confirmed and RESP protocol implemented

The user explicitly confirmed `functional = B3LYP` and authorized the RESP
revision. The current `copolymer-input` path now generates two ORCA inputs per
QM model: a gas-phase B3LYP Opt/Freq input and a gas-phase
`B3LYP/6-311++G(d,p)` native RESP single-point input that reads the optimized
geometry. Models containing any atom with formal charge below zero use
`6-31+G(d,p)` for Opt/Freq; all other neutral/cationic models use
`6-31G(d,p)`. The model plan records the formal-negative atoms, classification,
exact routes, phase, input/output paths, geometry handoff, and RESP penalty.

CU/state packages now include dedicated start and end models in addition to
unique internal CU and branch/linker/branch models. Real H terminal caps are
part of the retained terminal region, while artificial methyl RESP caps remain
excluded from the residue charge constraint. New packages therefore obtain
terminal charges directly from ORCA RESP. The former inferred-terminal-H
completion is disabled by default and requires the explicit
`--allow-legacy-terminal-charge-completion` option for historical packages.

The ORCA runner now executes Opt/Freq first, starts RESP only after normal
termination, geometry convergence, an accepted frequency gate, and creation of
the optimized XYZ, and can resume at the RESP stage after interruption.
Equivalent-output reuse compares the two-stage protocol and copies both stage
outputs plus the optimized geometry; legacy one-stage packages remain readable.

An auditable system-181 input package was generated at
`run_xpoly/181_adipate_resp_gas_b3lyp_20260826`. It contains six unique models:
`CU0_START`, `CU0_NORMAL`, shared `CU1-CU8_NORMAL`, `CU9_NORMAL`, `CU9_END`, and
the `+2` branch/linker/branch product. The two CU0 models were correctly
classified as formal-negative due to sulfonate and use `6-31+G(d,p)`; the four
other models use `6-31G(d,p)`. Every RESP stage uses `6-311++G(d,p)` in gas
phase. No ORCA calculation was launched during this implementation. Validation
passed with 140 pytest tests, the standalone smoke suite, and dedicated
two-stage RESP protocol tests.

### 2026-08-26: Restarting the workflow from chemical input

After completing the gas-phase B3LYP RESP revision, the user chose to restart
the system-181 adipate workflow step by step from `copolymer-input`. The first
stage will only parse, normalize, and audit the chemical information and
generate the new package; Foyer typing and ORCA execution remain separate
subsequent gates.

The user then ran `copolymer-input` successfully for
`181_ADIPATE_B3LYP`, writing `run_xpoly/181_adipate_b3lyp_v2`. Independent
inspection confirmed `chemical_input_audit.accepted=true`, reacted-product
target charge `+2`, six dedicated RESP models, gas-phase inputs only, diffuse
Opt/Freq treatment for the two sulfonate-containing CU0 models, and a common
`B3LYP/6-311++G(d,p)` RESP single point for every model. No `SMD` or `CPCM`
directive was present.

The subsequent `copolymer-cu-state-typing --run-foyer` stage completed with
798 projected atoms and zero final missing types. Detailed provenance showed
690 `foyer_native_oplsaa` assignments and 108
`clp_ionic_2008_state_specific_parameter_layer` assignments. Forty of those
CL&P-layer atoms had no raw Foyer match, so `missing_types=0` means the audited
combined OPLS-AA/CL&P typing layer is complete, not that stock Foyer alone
typed every ionic environment. No reference-RTP fallback was used.

The lightweight RESP equivalence audit then passed for all six models. It
identified 82 graph-equivalence groups and no group crossed the retained versus
artificial-RESP-cap boundary. Retained/cap atom counts were 35/4, 34/8, 15/8,
16/8, 17/4, and 87/16 for the start-CU0, normal-CU0, shared-CU1-CU8,
normal-CU9, end-CU9, and branch/linker/branch models respectively. Their target
charges were `0, 0, 0, 0, 0, +2`.

During the first five-model ORCA batch, `cu_state_000_resp` and
`cu_state_002_resp` through `cu_state_004_resp` completed both Opt/Freq and
RESP normally. All five Opt/Freq jobs converged and passed the significant
imaginary-frequency gate. `cu_state_001_resp` completed Opt/Freq normally; its
RESP SCF converged after 12 cycles but the output stopped during the subsequent
exchange-energy recomputation without an ORCA error or normal-termination
marker. This is classified as an externally interrupted RESP stage, not an SCF
or chemistry failure, and can be resumed without repeating Opt/Freq.

The resumed `cu_state_001_resp` RESP single point then terminated normally in
about 85 seconds. All five ordinary/terminal models passed the strict
Opt/Freq/RESP gate. The package-level command still reported `success=False`
only because `branch_state_005_resp` had not yet been executed: all 576
uncovered projected rows belonged to `CU1-CU8_BRANCH` or `XLINK`, while no
ordinary or terminal residue atom remained uncovered.

For the 103-atom `branch_state_005_resp` model, the user proposed increasing
the single-job ORCA allocation from 8 to 16 processes. The host exposed 32
logical CPUs and approximately 97 GiB available memory. With `%maxcore 1200`
per process, the nominal 16-process ORCA allocation is about 19.2 GB plus
overhead, so this change is acceptable while `--max-parallel 1` prevents
concurrent ORCA jobs from multiplying that memory demand.

At the first status check of the 16-process branch-model run, the 103-atom
Opt/Freq job was healthy and actively updating. It had reached geometry cycle
63 after about 2 h 14 min. SCF solutions were converging, energies continued to
decrease monotonically, and no ORCA runtime error was present. Geometry was not
yet close to the full gate: RMS gradient was about `1.33e-4` versus a
`1.0e-4` tolerance, maximum gradient about `7.39e-4` versus `3.0e-4`, and the
maximum step remained at `0.300` versus `0.004`. The flexible linker was still
undergoing substantial conformational relaxation; frequency and RESP stages
had not started.

The user noted that large crosslinkers make the RESP stage expensive. The
important technical distinction is that the present bottleneck is not the
linear RESP fit itself, but the electronic-structure preparation required for
the full reacted model: flexible-linker B3LYP geometry optimization followed by
the harmonic Hessian. The final `B3LYP/6-311++G(d,p)` RESP single point is
expected to be much shorter than the 103-atom Opt/Freq job. Future performance
work should therefore preserve the full reacted-model charge fit while testing
audited low-cost preoptimization (for example xTB or a composite DFT method),
better initial conformers, exact graph/protocol result caching, and size-aware
scheduling. Splitting the reacted model into independently charged fragments or
silently skipping frequency analysis would reduce cost but changes the
parameterization assumptions and should not become the default without a
separate validation study.

For future large local crosslink fragments, the preferred preoptimization
cascade is `RDKit/UFF -> gas-phase ORCA Native-GFN2-xTB Opt -> existing B3LYP
Opt/Freq -> B3LYP/6-311++G(d,p) RESP`. ORCA 6.1.1 provides a native GFN2-xTB
implementation through `Native-GFN2-xTB`/`Native-XTB2`, so this adds no external
xTB dependency and preserves the same molecular charge, multiplicity, atom
order, and gas-phase policy. An optional `r2SCAN-3c Opt` intermediate may be
benchmarked for exceptionally flexible models, but should be enabled only if
it reduces total wall time or B3LYP cycles. The existing full B3LYP Opt/Freq
and final RESP gates remain authoritative; the preoptimization geometry is
initialization evidence, not a substitute. The currently running branch job
should not be interrupted to introduce this change.

The user correctly clarified that the current branch RESP model is already a
local crosslink fragment, not a whole-polymer or whole-CRU model. Its topology
is two `resp_cap-branch_residue-resp_cap` units connected by the complete
crosslinker. The 103-atom cost therefore comes mainly from the chemically long,
flexible crosslinker plus two branch residues and four methyl caps. Any further
QM-size reduction would require truncating or fragmenting the crosslinker
itself, which is a materially different approximation. For exactly symmetric
branch/crosslinker products, a future half-model strategy could be benchmarked
against the present full local model, but it should be enabled only after graph
symmetry is proven and junction/split-boundary charges agree within declared
tolerances. Low-cost preoptimization remains the least invasive acceleration.

### 2026-08-26: using an xTB-optimized geometry directly for RESP

The user proposed a more aggressive fast path for large crosslinked RESP
models: optimize the gas-phase model with GFN2-xTB, then skip the B3LYP
Opt/Freq stage and calculate the ESP directly at
`B3LYP/6-311++G(d,p)` on the xTB geometry. This is technically valid as a
defined charge protocol, provided that it is described accurately as
`xTB geometry + DFT ESP + constrained RESP`; it does not use xTB atomic
charges.

This path must initially remain distinct from the strict production protocol.
GFN2-xTB is designed to provide broadly useful molecular geometries at low
cost, but an xTB stationary point is not necessarily a B3LYP stationary point.
Moreover, ESP-fitted charges are conformation dependent. This matters especially
for the present flexible, doubly charged 103-atom branch/linker model, where
torsions and intramolecular hydrogen bonds can change the DFT electrostatic
potential even when local bond lengths look reasonable. An xTB frequency check
can verify an xTB minimum, but cannot replace the B3LYP frequency gate.

The preferred implementation design is therefore three explicit modes:

1. `strict`: GFN2-xTB preoptimization, B3LYP Opt/Freq, then B3LYP RESP ESP.
2. `fast`: GFN2-xTB Opt, then B3LYP RESP ESP directly, with an audit caveat.
3. `adaptive`: GFN2-xTB Opt, one B3LYP energy-gradient calculation, and either
   direct RESP when the geometry is sufficiently close to a B3LYP stationary
   point or fallback to B3LYP Opt/Freq.

The currently running full B3LYP result should serve as the calibration
reference. Before the fast route is promoted, compare xTB-direct and strict
results using heavy-atom RMSD, key junction torsions and hydrogen-bond topology,
the B3LYP gradient at the xTB geometry, retained-atom RESP MAE/RMSE/maximum
difference, fragment charge sums after constraint projection, changes after RTP
rounding to three decimals, and preferably ESP error on an independent grid.
Thresholds should be calibrated from these paired calculations rather than
presented as universal constants. Until that validation is complete, `strict`
remains the default and `fast` is an explicitly audited acceleration option.

At the subsequent live status check, the strict 103-atom branch calculation was
still healthy at B3LYP geometry cycle 90 and its output file was actively being
updated. At cycle 89, RMS and maximum gradients had passed their thresholds
(`4.62e-5 < 1.0e-4` and `2.30e-4 < 3.0e-4` Eh/bohr), but energy change, RMS
step, and maximum step had not (`-9.91e-5`, `1.25e-2`, and `1.96e-1` versus
respective tolerances `5.0e-6`, `2.0e-3`, and `4.0e-3`). Cycle 90 SCF
converged normally in ten iterations. No ORCA error was present; frequency and
RESP stages had not started. The remaining optimization behavior is therefore
consistent with slow flexible-coordinate relaxation rather than electronic
structure failure.

By the next live check, the same job had advanced to geometry cycle 100. The
latest completed convergence table showed a new flexible-coordinate transition:
the maximum dihedral displacement was `12.38 degrees`, while the energy still
decreased by `2.90e-4 Eh`. Consequently RMS and maximum gradients temporarily
rose to `2.22e-4` and `9.36e-4 Eh/bohr`, and the geometry gates were again not
met. Cycle 100 remained active with normal SCF progress and no ORCA error. This
is interpreted as movement into another lower-energy conformational basin, not
as a calculation failure, and further illustrates why xTB preoptimization is
worth benchmarking for large flexible RESP models.

The strict `branch_state_005_resp` calculation subsequently completed
successfully. B3LYP/6-31G(d,p) optimization converged at geometry cycle 121,
and the Opt/Freq ORCA job terminated normally after `20957.3 s`. The frequency
calculation produced 309 modes and one very small negative mode at
`-6.64 cm-1`; this is above the declared significant-imaginary threshold of
`-20 cm-1`, so the frequency gate accepted it as a flexible soft mode. The
gas-phase B3LYP/6-311++G(d,p) ESP/RESP job then terminated normally in
`475.8 s`.

Minimum-L2 constraint projection used 68 explicit equivalence/net-charge
constraints for the branch model. Its retained crosslinked fragment charge is
`+2.000000 e`, the maximum post-constraint residual is approximately
`2.22e-15 e`, and three-decimal rounding preserves the target `+2` charge and
the declared equivalences. The package-level audit reports `success=true`,
`production_ready=true`, 399 unique residue charge rows, zero uncovered
projected atoms, no missing successful models, no legacy terminal-charge
completion, and no caveat. Thus all six dedicated RESP models now pass the
strict gas-phase B3LYP Opt/Freq/RESP workflow.

The subsequent CU-state force-field draft for `181_ADIPATE_B3LYP` was generated
successfully. It contains 21 residue definitions, 16 `specbond.dat` rules, zero
missing projected atom types, zero missing RESP charges, and zero conflicting
duplicate projections. Graph-driven improper generation found 114 candidates:
106 were written as RTP assignments and eight as cross-special-bond templates,
with zero unresolved candidates. `rtp_ready_for_pdb2gmx=true`. The draft audit
intentionally keeps `production_ready=false` until the generated independent
GROMACS package passes `pdb2gmx`, `grompp`, and exact bonded/improper assignment
checks; this is a normal pending validation gate rather than a force-field draft
failure.

The independent GROMACS force-field package for the new adipate-linked 181
chemistry was then generated successfully at
`generated_forcefield/10Q5_181_ADIPATE_B3LYP.ff`, with zero missing atom-type
rows. The package audit still contains a generic statement that RESP charge
replacement is pending. For this run that phrase is stale: the dedicated RESP
audit is already production-ready and the generated RTP draft contains the
constrained charges. The remaining real gates are target-coordinate generation,
`pdb2gmx/specbond`, bonded-parameter completeness, cleanup, annealing, and final
QC. The static caveat wording should be corrected in a later code-maintenance
change, but it does not invalidate this package.

The first external `dry2d-build` attempt for the adipate-linked 181 package
returned `accepted=false`. The chemistry package, target-scale validation, and
uncrosslinked 10-chain/150-CU coordinate build had succeeded, and `pdb2gmx`
itself returned zero and wrote all ten chain ITP files plus the GRO and top-level
topology. The actual blocker was a workflow bug in first-dry relaxation: it
required `generated_forcefield/effective_central_bond_parameters.json` to exist
before EM, even though this optional file is only produced for packages that
need separately fitted effective central-bond torsions. The later topology path
already handled its absence correctly as an accepted no-op.

The first-dry path now follows the same policy. When the optional effective
torsion specification is absent after successful `pdb2gmx`, it writes an
audited `accepted=true`, `applied=false` installation record with reason
`package_has_no_effective_central_bond_parameter_spec`, then proceeds to EM.
A regression test verifies that EM, annealing, and post-EM are reached in this
case. All seven tests in `test_first_dry_formal_annealing.py` pass. Re-running
the same non-overwriting/resumable `dry2d-build` command is sufficient; RESP,
typing, force-field generation, and the uncrosslinked chain build do not need to
be repeated manually.

During external resumption, the activated `.conda_xpoly_test` shell exposed an
`xpoly-mainline` wrapper from another environment, while its own `python` could
not import `xpoly_mainline`. An editable pip installation then failed because
PEP 517 build isolation attempted to download `setuptools>=68` from PyPI and the
host's SSL certificate validation failed. This is an environment/install issue,
not a chemistry or workflow failure. The deterministic offline workaround is
to prepend the source root `xpoly_mainline_20260718` to `PYTHONPATH` and invoke
`python -m xpoly_mainline.cli`; this guarantees that the active Python executes
the patched source without downloading or installing anything. A future clean
environment should use an offline-capable editable install with build isolation
disabled, after verifying that its local setuptools version satisfies the build
requirement.

The `.conda_xpoly_test` environment contained setuptools `68.2.2`, which
satisfies the package build requirement. The editable installation therefore
succeeded offline with `pip --user --no-build-isolation --no-deps`; the later
PyPI SSL message was only pip's update/version check and did not invalidate the
installation. Import verification now resolves `xpoly_mainline` directly to
the working source tree under `xpoly_mainline_20260718`, so subsequent external
runs will use the first-dry effective-parameter no-op fix.

The resumed adipate-linked 181 `dry2d-build` then passed the optional-file gate
and exposed a real bonded-parameter omission during the first-dry `grompp`.
GROMACS reported 450 missing Ryckaert-Bellemans interactions. They collapse to
only two bonded-class patterns, `XPYN-CT-CT-CT` and `XPYN-CT-CT-HC`: three
instances per ionic CU0, 15 CRUs per chain, and ten chains. These are ordinary
torsions in the alkyl substituent attached to pyridinium N, not new adipate
junction parameters.

The pinned CL&P III source already provides the exact corresponding
`NA-CT-CT-CT` and `NA-CT-CT-HC` OPLS Fourier rows. `XPYN` is xpoly's distinct
bonded class for that same N-substituted pyridinium nitrogen. The two source
rows were therefore added to the existing CL&P ionic parameter layer and
converted exactly to GROMACS RB coefficients by the existing conversion
function. They are classified as direct CL&P III parameters, DOI
`10.1021/jp063901o`, not as provisional overlays. Regression tests now assert
both generated RB rows and their provenance policy.

After regenerating both the source chemistry package and the staged dry2d
force-field package, the same 25,520-atom first-dry topology passed `gmx grompp`
with return code zero. All 450 missing-RB errors disappeared. One nonfatal
warning remains for a 7.661 nm direct distance between excluded atoms in the
coarse uncrosslinked seed; the ensuing first EM and normal topology-aware
geometry gates must still assess that structure. The expensive cleanup and
11 ns annealing were deliberately not launched as part of this focused
parameter regression.

On the next external resume, the corrected first-dry topology passed
`pdb2gmx/grompp` and entered the initial uncrosslinked-film steepest-descent EM.
At the status check it was actively progressing near step 2000 of a maximum
100000, using one GPU for short-range nonbonded work, one MPI rank, and eight
OpenMP threads. The potential energy had fallen substantially, but the
instantaneous maximum force still fluctuated well above the `500 kJ mol-1
nm-1` target, as expected for the coarse packed seed. It had not yet reached
the 11 ns first-dry annealing, balanced crosslink selection, linker insertion,
cleanup, or post-crosslink annealing stages. Process status from the Codex PID
namespace is not authoritative for externally launched jobs; continuing log
growth and increasing GROMACS step number are used instead.

A later status check found the same first-dry EM still progressing normally,
from step 14360 to 14606 during observation. The potential had crossed below
zero and continued decreasing (about `-1.12e4 kJ/mol` at the latter sample),
while the best recent force excursion was about `2610 kJ mol-1 nm-1`, still
above the `500` convergence gate. The repeatedly highest-force atom was global
atom 15948, residue N07 atom C71 in the coarse uncrosslinked seed. No final EM
GRO or annealing TPR/checkpoint existed yet, so the workflow remained before
the 11 ns first-dry anneal and all crosslink-selection stages.

At the subsequent check, first-dry steepest-descent EM remained active near
step 15656. Potential energy continued to decrease to about `-2.80e4 kJ/mol`.
The lowest force in the inspected window was about `2459.6 kJ mol-1 nm-1`,
still above the `500` gate, and the same N07/C71 atom remained the dominant
force site. No EM final GRO or annealing TPR/checkpoint had yet been produced.

The first-dry EM command was confirmed as `gmx mdrun -ntmpi 1 -ntomp 8
-deffnm first_dry_em -v -nb gpu -pme cpu -bonded cpu -cpt 4 -gpu_id 0`.
GROMACS did select the GPU for short-range nonbonded kernels and used eight
OpenMP threads, so the delay was not caused by silently falling back to an
all-CPU run. Two performance/geometry factors were identified. First, the
current MDP uses `nstlist=1`, rebuilding the neighbor list every minimization
step even though GROMACS recommends a value near 20 for GPU Verlet runs.
Second, the coarse seed began at approximately `Epot=4.1e10 kJ/mol` and
`Fmax=1.5e10 kJ mol-1 nm-1`, with several listed 1-4 distances beyond the
table range; therefore steepest descent must remove unusually severe initial
strain. The present run should not be interrupted solely for performance, but
future first-dry runs should test `nstlist=20`, explicit CPU pinning, and a
better geometric pre-relaxation seed.

At the user's request, the external adipate-linked 181 dry2d process and its
`first_dry_em` child were terminated with SIGTERM. Log growth stopped and no
annealing or crosslink stage was launched. The last recorded minimization step
was 24009, with `Epot=-1.21706e5 kJ/mol` and `Fmax=7282.75 kJ mol-1 nm-1` for
that trial step. No converged `first_dry_em.gro` was written, so a future rerun
cannot resume this steepest-descent trajectory from a final coordinate file;
the seed/EM strategy should be improved before restarting.

Visual inspection by the user correctly identified that the newly inserted
uncrosslinked chains were structurally wrong. A topology-aware measurement
confirmed a severe coordinate/topology mismatch: in every 2552-atom chain,
1586 of 2701 topology bonds had MIC lengths above 0.25 nm, 1566 exceeded 0.50
nm, and the worst nominal bonds were about 7.6 nm. These are not packing
overlaps and cannot be repaired by a long EM. The affected
`uncrosslinked_dry_membrane.pdb`, `uncrosslinked_pdb2gmx.gro`, and interrupted
EM artifacts are invalid and must not be reused.

The root cause is that `dry2d_integrated.py` selected its old coarse
`ordinary CRU-neighborhood graph coordinates are tiled along the chain`
branch. It did not call the previously validated PolyConf path in
`polyconf_dry_builder.py` / `build_polyconf_dry_box.py`. The validated 181
reference instead builds an RTP-ordered 150-CU single chain with PolyConf,
audits every inter-residue junction, and inserts ten intact chains with
xy-periodic distance checks and strict whole-molecule z bounds. Its accepted
box had all atoms inside, a 0.319609 nm minimum interchain distance, and the
subsequent 11 ns first-dry result had zero bond failures.

The required correction is architectural rather than an EM tuning change:
`dry2d-build` must use the generalized PolyConf chain/template/packing path,
and pre-EM validation must reject any structure with unreasonable topology
bond MIC lengths, residue atom-order mismatch, missing junction bonds, or
atoms outside the nonperiodic z bounds. A seed failing this hard gate must
never be sent to GROMACS.

The agreed recovery strategy separates an immediate system-181 repair from the
permanent generalized fix. Because changing the crosslinker from the earlier
181 case to the adipate linker does not change the uncrosslinked polymer CRU,
the already validated PolyConf single-chain geometry may be reused as a
coordinate reference only. Atom/residue names must be remapped against the new
RTP, and all charges, atom types, and topology must still come from the current
adipate package. Ten intact chains should then be packed into a fresh run
directory and stopped at a new pre-EM hard gate for machine and visual review.
The invalid run remains untouched as an audit counterexample. Only after the
new box passes exact atom-order, residue-sequence, junction-bond, topology-bond
MIC, interchain-distance, and z-bound checks should first-dry EM be allowed.

The next live check found first-dry EM near step 23214. Potential energy had
continued down to approximately `-1.1545e5 kJ/mol`; the lowest force in the
recent inspected window was about `1393 kJ mol-1 nm-1`, closer to but still
above the `500` threshold. The dominant force remained atom 15948. No final EM
GRO or first-dry annealing TPR/checkpoint existed, so execution was healthy but
still inside the initial steepest-descent stage.
## 2026-08-27: restart after RESP and replace the invalid coarse dry-chain path

The `181_ADIPATE_B3LYP` workflow was restarted from the completed RESP
checkpoint. The RESP audit remains successful and production-ready; the
GROMACS package was regenerated successfully with zero missing atom types.

The previous monolithic `dry2d-build` output under
`run_xpoly/181_adipate_b3lyp_v2_dry2d/` is quarantined as invalid. Its old
coordinate branch tiled ordinary CRU-neighborhood coordinates and produced
thousands of unphysical topology-bond lengths. Energy minimization must not be
used to repair that construction error.

`polyconf_dry_builder.py` now has a manifest-driven template adaptation mode.
It uses the validated historical PolyConf construction geometry only as a
coordinate source, maps stable source-atom identities to the current RTP atom
names, restores residue-specific left/right port names after PolyConf, and
orders every residue exactly as the current RTP requires. It explicitly does
not reuse historical charges or force-field parameters. Existing historical
templates and validated runs were not modified.

For the rebuilt 181 adipate system:

- all 12 ordinary/start/end residue templates match the current RTP;
- one 150-CU chain contains 150 residues and 2552 atoms;
- all 149 inter-residue junctions are present, with C-C distances of
  1.528114-1.530382 A;
- every residue atom order matches the current RTP;
- single-chain `pdb2gmx` generated 2701 bonds, 4800 angles, 7476 proper
  dihedrals, and 780 impropers at net charge approximately zero;
- single-chain and repeated-10-chain `grompp` parameter gates both pass;
- the packed pre-relaxation box contains 10 chains, 1500 residues, and 25520
  atoms, with no chloride ions at this uncrosslinked stage;
- z coordinates lie within 0.138833-11.829129 nm of the 12 nm box, and the
  minimum interchain distance is 0.260588 nm versus the 0.25 nm gate;
- all 1500 packed residue atom orders already match the single-chain topology,
  so no coordinate reorder was applied.

The current visual-inspection checkpoint is
`run_xpoly/181_adipate_b3lyp_v2_polyconf_rebuild/uncrosslinked_build/box.gro`.
No first-dry EM or annealing has been started from this rebuilt structure yet.
The consolidated audit is
`run_xpoly/181_adipate_b3lyp_v2_polyconf_rebuild/post_resp_rebuild_checkpoint.json`.

### Clarification: errors originally encountered immediately after RESP

The rebuilt path did not reproduce two historical post-RESP errors because it
used the already patched source and regenerated force-field package. This must
not be interpreted as evidence that the original continuation had no error.

The first original `dry2d-build` failure was a workflow bug: first-dry
relaxation incorrectly required the optional
`effective_central_bond_parameters.json` file even for a package that did not
need separately fitted effective central-bond torsions. This was corrected to
an audited accepted no-op when the optional specification is absent.

After that gate was corrected, `grompp` exposed the substantive force-field
error: 450 missing Ryckaert-Bellemans torsions, reducing to two bonded-class
patterns, `XPYN-CT-CT-CT` and `XPYN-CT-CT-HC`. These occur in the alkyl
substituent attached to the pyridinium nitrogen, not at the new adipate
crosslinker junction. The exact source terms already existed in CL&P III as
`NA-CT-CT-CT` and `NA-CT-CT-HC`. Because `XPYN` is xpoly's collision-free name
for that chemically corresponding N-substituted pyridinium bonded class, the
CL&P III Fourier terms were retained under `XPYN`, converted to GROMACS RB
coefficients, and recorded with DOI `10.1021/jp063901o`. Regeneration removed
all 450 missing interactions. The present single-chain and 10-chain `grompp`
passes therefore verify the correction; they do not erase the original
failure from the audit trail.

### 2026-08-27: why the late 450-torsion failure is an architectural blocker

The user correctly identified the 450 missing RB terms as a major issue. It
shows that `missing_atomtypes=0` and successful RTP generation do not establish
bonded-parameter completeness. The workflow had enough typed graph information
before ORCA/RESP to enumerate these torsions, yet detected them only after an
expensive 103-atom B3LYP Opt/Freq/RESP calculation and construction of a
25,520-atom topology. This ordering is unacceptable for a general production
workflow.

The required early gate is a typed-graph bonded-coverage audit, run after atom
typing/external-layer mapping and before expensive RESP execution. It must
enumerate unique bonds, angles, proper dihedrals, impropers, and 1-4-generating
paths for ordinary CRU neighborhoods, terminal states, every branch state,
crosslinker, inter-residue connection, and specbond reaction product. Resolution
must reproduce GROMACS exact/wildcard precedence and classify every term as
native GROMACS, direct external source, documented analogue transfer, newly
fitted, ambiguous, or missing. Missing or ambiguous terms must block RESP by
default. Small ordinary and crosslinked `pdb2gmx/grompp` probes remain a second,
independent post-package gate.

Source inspection also refined the provenance of the two repaired torsions.
The official CL&P N-butylpyridinium GROMACS example explicitly instantiates an
`NA-CT-CT-CT` torsion, so use for an N-alkyl pyridinium chain is not an arbitrary
guess. However, the coefficient rows `NA-CT-CT-CT` and `NA-CT-CT-HC` occur in
the CL&P `il.ff` database under the dialkylimidazolium 2004 section. They are
therefore better described as CL&P database alkyl-chain torsions transferred
with support from the official N-butylpyridinium example, not as parameters
directly fitted specifically for the present pyridinium-polymer side chain.
The existing audit/comment claiming unqualified “Direct CL&P III pyridinium”
provenance is too strong and must be corrected. A passing `grompp` proves
functional coverage, not physical accuracy.

Until the early coverage gate and corrected provenance policy are implemented,
the rebuilt pre-EM geometry checkpoint remains accepted as geometry, but the
force-field workflow and complete membrane are not production-ready. No EM or
annealing should be launched from this checkpoint yet.

The user agreed that the central problem is workflow ordering. The previous
pipeline implicitly treated successful atom typing as evidence that force-field
parameterization was ready, even though atom types are only lookup keys. The
decision to spend resources on ORCA/RESP must instead be made only after all
typed interactions expected in ordinary, terminal, branching, crosslinker, and
reacted states have been enumerated and resolved. This is now a required
mainline design rule:

```text
chemical/state graphs
-> atom typing and external-layer mapping
-> complete bonded/1-4 coverage and provenance gate
-> user-visible missing/ambiguous parameter report
-> only then ORCA/RESP
```

This ordering also gives the user an early decision point: continue with the
chosen force field, select another force field, approve a documented analogue
transfer, or perform targeted parameter fitting. Expensive charge calculations
must not conceal or postpone that decision.

Clarification of the two missing torsion terms: the numerical
`NA-CT-CT-CT`/`NA-CT-CT-HC` rows are catalogued in the CL&P database under the
dialkylimidazolium parameter section, so they should not be described as having
been fitted specifically to the present pyridinium polymer. The official CL&P
N-butylpyridinium topology nevertheless invokes the same rows for its
`pyridinium-N+-CH2-CH2-C/H` local environment. Their use is therefore an
officially documented transfer to pyridinium, rather than either an arbitrary
xpoly guess or a pyridinium-specific direct fit.

The user accepted this `documented analogue transfer` classification and the
use of these two torsion terms. They are no longer a parameter-approval blocker,
provided that generated audits preserve both layers of provenance: the CL&P
database row and the official N-butylpyridinium topology that applies it. The
remaining architectural blocker is the absence of a generic pre-RESP bonded
coverage/provenance gate; the same discovery and user decision must occur
before expensive QM work in future systems.

The agreed next implementation is now concrete. Add an explicit CLI stage
between CU-state typing and RESP, tentatively
`copolymer-cu-state-bonded-coverage`. It must operate on the already typed
ordinary-neighborhood and crosslinked-neighborhood graphs, including terminal
states, directional inter-CU ports, branching states, the full crosslinker,
and post-specbond/reaction connections. It must not require a full membrane.

The stage will enumerate every unique bond, angle, proper dihedral, improper,
and 1-4-generating path; map atom types to GROMACS bonded classes; reproduce
GROMACS exact/wildcard matching precedence; and emit per-interaction JSON/CSV
records containing multiplicity, matched row, source, provenance class, and
status. Provenance classes include native GROMACS, direct external source,
documented analogue transfer, newly fitted, ambiguous, and missing. The
accepted XPYN alkyl torsions are recorded as documented analogue transfers
with both CL&P database and official N-butylpyridinium-example evidence.

`copolymer-cu-state-resp --execute` must refuse to start unless this coverage
audit is accepted, except under an explicit, prominently audited expert
override. Missing and ambiguous terms fail the gate. After RESP and package
generation, small ordinary-chain and crosslinked-product `pdb2gmx/grompp`
probes remain mandatory independent verification; full-system `grompp` is the
final integration gate rather than the first point at which missing parameters
can be discovered.

### 2026-08-27: generic pre-RESP bonded coverage gate implemented

The agreed workflow-order correction is now implemented in the mainline. The
new `copolymer-cu-state-bonded-coverage` CLI stage consumes every complete
ordinary and reacted CRU-neighborhood typing graph. It is chemistry-agnostic:
it does not contain system-181 residue names, CU indices, adipate rules, or
pyridinium-specific graph traversal. For every supplied graph it enumerates
bonds, angles, four-atom proper paths, graph-generated planarity impropers, and
1-4-generating paths. It then resolves:

```text
Foyer/external atom type
-> exact GROMACS ffnonbonded atom-type row
-> GROMACS bonded class
-> highest-specificity exact/wildcard ffbonded row
-> parameter and provenance
```

External parameter families remain modular registries. The CL&P layer is one
such registry, not a hard-coded assumption of the coverage algorithm. A pure,
side-effect-free per-atom state remapper was factored from the existing CL&P
typing code so full typing graphs and projected RTP atoms use identical ionic
state logic. The two `XPYN-CT-CT-CT/HC` terms carry their exceptional but
accurate `documented_analogue_transfer` provenance; this is metadata attached
to those registered rows, not a system-specific acceptance shortcut.

The gate writes `cu_state_bonded_coverage.json` and
`cu_state_bonded_coverage.csv`. Missing atom types, missing bonded classes,
missing parameters, incompatible 1-4 defaults, unresolved impropers, and
conflicting equal-specificity parameter rows all reject the audit.
`copolymer-cu-state-resp --execute` now checks this audit before resolving or
starting ORCA. The expert option `--allow-unaccepted-bonded-coverage` can bypass
the gate, but always writes
`cu_state_resp_bonded_coverage_gate_audit.json`; it is not silent.

The real 181-adipate package exercised nine full neighborhood models. The
audit found 400 unique interaction requirements: 390 resolved and 10 missing.
The accepted XPYN alkyl-chain torsions are among the resolved terms. The ten
remaining classes are one junction angle and nine junction proper torsions,
all around the reacted `pyridinium-N+-CH2-CH(OH)-O`/local crosslinker
environment. This is a scientifically useful rejection: the old order would
have exposed these classes incrementally only after RESP and topology build.
The current package must therefore remain non-production-ready until those ten
requirements receive reviewed native, documented-transfer, or fitted
parameters. No parameter was invented merely to make the gate pass.

Regression verification used the existing project environment and passed all
147 tests. An explicit ordering probe supplied a nonexistent ORCA executable;
RESP was still rejected by the bonded-coverage gate first, proving that no
ORCA resolution or execution occurs before parameter coverage acceptance.

### 2026-08-27: standalone uncrosslinked-chain dry-box packing stage

At the user's request, the next repair was deliberately kept separate from the
new bonded-coverage gate. The scope is only the operation that inserts rigid
copies of one already validated, PolyConf-built uncrosslinked chain into an
empty dry-film box. It does not generate chemistry, run RESP, add crosslinkers
or chloride, generate topology, minimize, or anneal.

The reusable implementation is exposed as:

```text
xpoly-mainline copolymer-uncrosslinked-pack
```

Its inputs are a complete chain PDB, chain audit, chain count, CUs per chain,
box dimensions, minimum interchain distance, trial limit, and random seed. The
packing logic is independent of residue names and polymer chemistry. It uses
full three-dimensional rigid rotations, xy periodic overlap checks, direct z
boundaries, and translations that keep every atom between the lower and upper
z faces. It never modifies internal chain coordinates except for the 0.001 nm
precision required by GRO output.

The default gate now requires a matching `accepted=true` chain audit with the
same atom and residue counts. An explicit `--allow-unvalidated-chain` option is
available only as an audited expert override. Additional output gates verify:

- the chain contains the requested number of CU residues and no retained
  PolyConf `Cx/Cy` guide atoms;
- PDB atom serials are unique and all CONECT references are valid;
- the source CONECT graph is one connected component;
- the exact coordinates written to GRO, rather than only unrounded in-memory
  coordinates, satisfy the requested interchain separation;
- all source CONECT bond lengths survive rigid placement and GRO rounding
  within 0.002 nm;
- every atom lies inside direct z boundaries, and no chloride is present at
  this pre-crosslink stage.

The first implementation review caught and corrected an audit-only defect in
which `residue_name_counts` counted atoms rather than residue instances. No
coordinate file was affected by that defect.

The real 181-adipate chain was repacked in the new non-overwriting directory
`run_xpoly/181_adipate_b3lyp_v2_uncrosslinked_pack_20260827/`. The result has
10 chains, 150 CUs per chain, 25,520 atoms, 1,500 residues, zero chloride, and
a 34.643224 x 34.643224 x 12.0 nm box. The source chain has 2,701 CONECT bonds
and one connected component. The minimum interchain distance in the written
GRO is 0.260501 nm, and the maximum written-vs-source bond-length deviation is
0.001342 nm. Its SHA-256 is exactly identical to the previously inspected and
accepted manual recovery box, providing a byte-for-byte regression oracle.

All 149 mainline tests pass. This stage remains standalone for now. After its
structure is visually accepted, it can be placed downstream of the pre-RESP
bonded coverage/RESP/RTP package stages and upstream of first dry relaxation,
without reusing the old synthetic typing-graph coordinate builder.

For the user's first terminal rerun, the standalone packing stage should read
the accepted 150-CU PolyConf chain and its adjacent audit, use 10 chains in the
historical 34.643224 x 34.643224 x 12.0 nm box, require 0.25 nm interchain
separation, and write to a new `181_adipate_b3lyp_v2_uncrosslinked_pack_user/`
directory. No upstream typing/RESP work or downstream GROMACS relaxation is
part of this command.

### 2026-08-27: uncrosslinked packing internalized in `dry2d-build`

The user clarified that `copolymer-uncrosslinked-pack` must not be a required
user-visible preparatory command. The normal command remains `dry2d-build`;
rigid packing is now its internal uncrosslinked-build stage. The standalone
subcommand remains only as a developer diagnostic and regression interface.

The deprecated synthetic implementation assembled chain coordinates by tiling
CRU-neighborhood typing graphs and adding coordinate jitter. It is retained in
the source only as an explicitly named legacy function and is no longer called
by `dry2d-build`. There is deliberately no silent fallback to that method.

Each chemistry package may now contain a portable
`uncrosslinked_chain_source/source.json` contract. The contract references a
PolyConf-built chain PDB and its accepted chain audit by relative path, records
their SHA-256 values, and supplies the dry-box dimensions, minimum interchain
distance, trial limit, and random seed. Package staging copies this optional
contract into the dry2d run. If it is absent, rejected, modified, or has the
wrong CU count, `dry2d-build` blocks before relaxation rather than making an
unreliable structure.

The internal packer now writes both GRO and PDB. The PDB contains explicit
chain IDs and TER records so that `pdb2gmx` preserves the ten polymer molecules.
It also writes the residue inventory expected by the balanced selector. The
current 181-adipate source package has been given the already validated 150-CU
chain contract; this reuses audited geometry, not a hard-coded system-specific
path in the Python code.

Validation of the internal staged-package path produced 10 chains, 150 CUs per
chain, 25,520 atoms, 1,500 residues, a minimum interchain distance of 0.260501
nm, and a maximum bond-length deviation of 0.001342 nm. The generated GRO has
the same SHA-256 as the previously inspected correct box. A real GROMACS 2024.4
`pdb2gmx` probe identified ten separate chains of 2,552 atoms and 150 residues,
returned zero, and reported total charge approximately zero.

First dry relaxation now fingerprints the exact uncrosslinked input PDB. An
old checkpoint/topology generated from a different or untracked box is moved
to `stale_stage_archive/` and retained for audit; it cannot be resumed against
the new box. The current regression suite contains 150 passing tests.

### 2026-08-27: first external `dry2d-build` run after internalization

The user launched the full `dry2d-build` command. Runtime inspection confirmed
that the package-local chain contract was staged, the new uncrosslinked build
audit passed with construction mode
`validated_polyconf_rigid_chain_packing`, and `pdb2gmx` completed for the ten
independent chains. The previous untracked first-relaxation directory was
preserved under `stale_stage_archive/first_dry_relaxation_untracked_input`.

At the time of inspection, GROMACS steepest-descent first-dry EM was actively
running and its stdout continued to grow. It had reached approximately step
979. Potential energy was decreasing, but maximum force was still fluctuating
above the 500 kJ mol^-1 nm^-1 convergence threshold, so the formal 11 ns
uncrosslinked-film annealing stage had not yet started. No fatal/error message
was present.

### 2026-08-27: dynamic crosslink endpoints and pre-dynamics bonded gate

The first complete external run exposed a stale chemistry assumption in the
reaction builder.  It still treated `CX16` as the second crosslinker endpoint,
whereas the current adipate linker generated from the input graph has endpoints
`CX1` and `CX17`.  Consequently only the A-side special bond was present and a
cross-special improper was constructed around a nonexistent B-side bond.  The
raw `ValueError` from graph-center inference was a symptom of that missing
bond, not an improper-definition problem.

The reaction builder now obtains both endpoint atom names and target distances
from the accepted generated specbond audit.  It rejects absent, duplicate, or
ambiguous endpoint roles instead of using linker-specific atom names.  The
topology gate also checks all expected special bonds before adding cross-special
impropers and converts malformed-improper evidence into a structured rejected
audit.  Rebuilding only the raw/topology stages against the already relaxed dry
source gave 240/240 special bonds, accepted cross-special improper augmentation,
and an accepted written-improper audit.  The failed `CX16` raw/topology output
was preserved under `failed_stage_archive/endpoint_CX16_20260827`.

After that correction, GROMACS exposed a separate, chemically real blocker:
2880 missing-parameter occurrences, which reduce to one angle and eight unique
canonical RB proper classes around the reacted
`pyridinium-N+-CH2-CH(OH)-O` endpoint.  The earlier pre-RESP coverage audit had
already represented these as ten directional requirements.  This confirms
that force-field coverage must be a hard gate before packing or long dry-film
dynamics, not merely a diagnostic discovered after RESP and an 11 ns anneal.

`dry2d-build` now recomputes CU-state bonded coverage immediately after staging
the chemistry package and target contract.  If unresolved classes remain, it
writes `dry2d_bonded_coverage_gate_audit.json` and a structured blocked
`dry2d_completion_audit.json`, then stops before uncrosslinked construction and
relaxation.  No guessed parameter is installed.  The accepted imidazolium QM
scan is retained as a method template, but its XINA parameters are not silently
renamed to XPYN; the pyridinium junction requires its own audited transfer or
QM validation.  All 154 tests pass after these changes.

The status of external parameter generators was also clarified.  LigParGen is
represented by standalone xpoly modules for charged-graph input preparation,
ITP parsing, graph-isomorphic atom mapping, torsion/1-4 extraction, and
comparison against QM scans.  It is a candidate/audit path, not an automatic
production fallback in the main CLI.  ACPYPE/GAFF2 currently exists only as a
recorded comparison experiment and is not integrated as a production module.
For the imidazolium endpoint, neither raw LigParGen/BOSS nor raw GAFF2 profiles
passed the adopted QM-profile gates; the accepted solution was the later
junction-specific effective-periodic fit.  The pyridinium endpoint should use
the same methodology: scan the three central bonds `XPYN-CT`, `CT-CO`, and
`CO-OH`, plus the `CO-CT-XPYN` angle, while treating LigParGen/GAFF2 values only
as auditable candidate priors.

### 2026-08-27: LigParGen candidate policy and accepted pyridinium endpoint fit

The user preferred retaining LigParGen as the practical way to propose missing
parameters. The resulting policy is therefore not to remove LigParGen, but to
use it as the first low-cost candidate generator and require quantitative QM
profile validation before installation. Raw generated parameters are never
silently promoted merely because they allow `grompp` to run.

For the 32-atom, charge +1 pyridinium reacted endpoint, the raw LigParGen/BOSS
candidate failed the `XPYN-CT`, `CT-CO`, and `CO-OH` profile gate, with R2 values
0.801, -8.375, and -7.034. The ACPYPE/GAFF2 periodic candidate also failed, with
R2 values 0.829, 0.029, and -5.137. The accepted independent effective-periodic
QM fit instead produced R2 values 0.963, 0.984, and 0.996, and an overall
three-fold cross-validation R2 of 0.960. The accepted fit and all work products
were moved from `/tmp` into the endpoint audit directory.

The effective-parameter exporter no longer hard-codes the imidazolium class
`XINA`; it reads the fitted angle class from the source audit, which correctly
gives `CO-CT-XPYN` here. Aromatic nitrogens can have two same-class ring-carbon
reference quartets. The parameter specification can now carry an explicit
reference-terminal atom-name pattern. For system 181, `C*4` selects the CU-local
`C4` role (`C24`, `C34`, ..., `C84`) and rejects the alternative `C*5` role.
Ambiguous or absent matches remain hard failures.

A full-network installation probe covered all 240 endpoints, replaced 240
target angles and 2640 original proper occurrences, and wrote 2160 accepted
periodic terms without changing the 1-4 pair count. GROMACS generated a TPR
with no missing parameters. The probe topology was intentionally not yet
neutralized and not yet geometrically cleaned, so its +240 charge and 1.703 nm
excluded-atom warning are tracked separately from parameter completeness.

The pre-dynamics CU-state bonded coverage gate now recognizes only explicitly
listed canonical classes in an accepted effective-model specification whose QM
source audits also exist and are accepted. This resolved 192 typed-model
occurrences and reduced the package from ten unresolved bonded requirements to
zero. The audit labels these as
`accepted_junction_specific_qm_fit`; it does not misclassify them as native
GROMACS `ffbonded.itp` rows.

The complete xpoly regression suite passes after these changes: 163 tests.

### 2026-08-28: remove accidental RDKit dependency from dry2d startup

An external `dry2d-build` launch in the user's `.conda_xpoly_test` environment
failed during module import because `effective_central_bond_topology` imported
the full QM torsion-fit module solely to parse `expected_class_tuple` from an
angle audit. That transitively required RDKit even though dry2d topology
installation does not perform chemical graph construction.

The audit-field parser was moved to the lightweight
`bonded_audit_fields.py` module. QM code re-exports the same function for
compatibility, while the topology installer imports the lightweight module
directly. A regression import with all `rdkit` imports deliberately blocked now
loads both `effective_central_bond_topology` and the main CLI successfully. The
full suite remains at 163 passing tests. The failed external invocation stopped
before creating its requested run directory, so no structure or checkpoint was
contaminated.

### 2026-08-28: scope-aware effective-parameter installation in dry2d

The 181 adipate dry2d run reached `pdb2gmx` for all ten uncrosslinked chains but
stopped before first-dry EM. The package contains a junction-local accepted QM
effective-parameter specification. The first-dry stage incorrectly tried to
install that specification into every uncrosslinked chain topology using an
empty special-bond endpoint table. All zero-count checks passed except the old
unconditional `all_covered_rows_removed` assertion, so the stage was rejected
and the selector later fell back to raw proxy coordinates.

The installer is now scope-aware. When empty endpoints are explicitly allowed,
no global model is present, and only junction-local models remain, installation
is an accepted no-op: `accepted=true`, `applied=false`, and
`not_applicable=true`. It leaves the topology byte-for-byte unchanged. Global
models are still installed and validated when present; crosslinked topologies
with special-bond endpoints retain all strict replacement-count checks. The
first-dry aggregate now derives `applied` and `not_applicable` from its per-chain
audits instead of claiming parameters were always applied.

A new regression test covers junction-only specifications on endpoint-free
topologies. The complete suite passes with 164 tests. A probe using the actual
181 chain-A topology and package specification also returned the expected
accepted no-op result with zero added periodic terms.

### 2026-08-28: proposed GFN2-xTB acceleration for bespoke valence fitting

xTB can perform relaxed dihedral scans through `$constrain` and `$scan`, so it
can replace the most expensive dense DFT constrained-optimization stage. The
recommended mainline policy is not to label an unvalidated xTB-only profile as
a production QM fit. GFN2-xTB should generate a dense forward/reverse relaxed
scan, followed by sparse DFT single-point anchors. The fitted torsion target
must be the reference profile minus the MM energy evaluated with the target
torsion disabled; fitting the raw xTB total-energy profile would double-count
nonbonded, bond, angle, and other torsional contributions.

For charged junctions, acceptance should emphasize the thermally relevant
region below 5 kcal/mol and require DFT-anchor agreement, provisionally RMSE no
larger than 0.5-1.0 kcal/mol, correct minima ordering, acceptable barrier error,
and no scan discontinuity, bond rearrangement, or proton transfer. Failed gates
trigger selective DFT relaxed rescans rather than a full dense DFT scan.
GFN2-xTB, not GFN-FF, is the default low-level energy method. Existing ORCA
ESP/RESP charges and OPLS 1-4 policy remain separate; an xTB torsion scan does
not determine RESP charges or 1-4 pair scaling.

References:
- https://xtb-docs.readthedocs.io/en/latest/scan.html
- https://doi.org/10.1021/acs.jctc.8b01176
- https://doi.org/10.1021/acs.jpcb.4c03167

### 2026-08-28: broader cost-reduction ladder for missing bonded parameters

The preferred strategy is a provenance-aware parameter ladder rather than a
full scan for every missing class: native GROMACS OPLS-AA, exact CL&P, a
documented analogue, LigParGen/ACPYPE candidate, sparse correction fit, then a
full reference scan only as the final fallback. For an analogue candidate,
xpoly can fit only `Delta V = E_reference - E_MM(candidate)` using 8-12
well-chosen points instead of refitting a full torsion from 24-72 optimized
points. Parameters are cached by canonical local chemical environment so the
same junction class is never recomputed unnecessarily.

Additional accelerations include reducing the capped fragment while preserving
the local charge environment, using 12-point/adaptive scans, optimizing scan
geometries with GFN2-xTB or r2SCAN-3c and applying higher-level single-point
energies, and running independent angles concurrently. Bonds and angles should
prefer a single optimized geometry/Hessian rather than scans. AIMNet2 is a
promising charged-species ML reference where its element/domain checks pass;
MACE-OFF23 and ANI-family models must not be used outside their charge or
element domains. Every shortcut remains subject to sparse high-level validation
and explicit parameter provenance.

References:
- https://doi.org/10.1021/acs.jcim.2c01153
- https://doi.org/10.1063/5.0040021
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12057637/

### 2026-08-28: reuse the validated chloride-insertion fallback

The 181 adipate dry2d run stopped after placing only 236 of the required 240
chloride counterions at a fixed 0.35 nm clearance. This was an integration
regression rather than an intrinsic packing failure. Earlier pyridinium and
imidazolium runs used fixed-clearance insertion successfully, and the frozen v5
topology gate already retries the established sequence 0.35, 0.30, 0.10, and
0.001 nm. The newer direct `dry2d-build` path had bypassed that retry policy.

The unvalidated in-call adaptive-placement prototype was removed. The existing
fixed-clearance implementation was retained, and the direct dry2d path now uses
the validated v5 retry sequence with a separate JSON record of every attempt.
The final small clearance is only a raw-coordinate insertion safeguard; it does
not waive topology, neutrality, cleanup, or final geometry gates.

On the actual 181 adipate raw crosslinked structure (32360 polymer atoms in a
4.9417 x 4.9417 x 12.0 nm box), the historical 0.30 nm fallback inserted all
240 chloride ions in 20312 trials and about 8 seconds. The installed GRO and
topology both contain exactly 240 CL entries, and the audited effective charge
is 0.0 e. The original `gmx insert-molecules` approach was also independently
probed on the same structure and inserted 240/240 ions, confirming that the box
has sufficient free volume. A GROMACS 2024.4 `grompp` probe of the neutralized
GRO/topology also succeeded and recognized 240 ion residues. Its one long
excluded-atom warning belongs to the raw post-crosslink geometry and remains a
cleanup responsibility. Related counterion and v5 regression tests pass.

### 2026-08-28: 181 adipate dry2d end-to-end acceptance

The resumed 181 adipate run completed the full production path with
`dry2d_completion_audit.accepted=true` and no remaining required gates. The
balanced selector chose exactly 120 crosslinks, the rebuilt topology carried
+240 e, and the validated 0.30 nm counterion fallback placed exactly 240
chloride ions in 19426 trials to produce a neutral system.

The make-dry pre-relaxation reduced the raw structure from 6054 bond failures
and 253 ring piercings to zero bond and angle failures and 38 piercings. One
geometry-repair/InterMol-LAMMPS-soft cycle then produced zero bond failures and
zero piercings. The subsequent GROMACS L-BFGS structure had Fmax 83.243317
kJ mol-1 nm-1 and passed neutral final QC.

The formal 11 ns GROMACS anneal reached 11000 ps and its post-annealing EM/QC
also passed: 33970 bonds checked with zero failures (maximum absolute bond
deviation 0.05242 A), 60960 angles checked with zero failures (maximum absolute
angle deviation 11.793 degrees), and 1500 rings checked with zero piercings.
The selected candidate passed all membrane hard gates, including 45 chain-pair
coverage, minimum partner degree 9, chain-pair maximum 5, endpoint CV 0,
thickness CV 0.02010, in-plane ratio 1.01774, xy crosslink CV 0.36324, and z
crosslink CV 0.22048. The final GRO, topology, candidate scores, and completion
audit are packaged under the run's `make_membrane_crosslinked/` directory.

### 2026-08-28: problems exposed by the first external-terminal run

The successful 181 adipate result establishes that the current research
workflow can complete end to end, but the external-terminal exercise also
showed that it is not yet a portable production workflow. The principal
problems are grouped below.

1. Environment and installation are not reproducible. The console entry point,
   editable source tree, `.conda_xpoly_test`, and `.conda_xpoly` could resolve
   different code or dependency sets. PEP 517 build isolation also attempted a
   network download and failed on the host certificate configuration. RDKit,
   GROMACS, LAMMPS, MPI, ORCA, Foyer, InterMol, and their versions need one
   checked environment contract and an `xpoly doctor` report.
2. xpoly is not self-contained. The dry cleanup path still invokes scripts from
   `pe_cc_smoke/`, and the InterMol compatibility path uses a hard-coded Python
   interpreter outside the active environment. Validated code must be migrated
   behind xpoly-owned APIs without changing the frozen historical workflows.
3. Failure ordering was inefficient. Missing bonded classes were initially
   discovered only after the expensive 103-atom B3LYP RESP work. The required
   order is atom typing, bonded-parameter coverage and provenance gates, then
   ORCA/RESP. This gate now exists, but it must become mandatory for every
   production command.
4. Force-field generality remains incomplete. Pyridinium support depended on a
   workspace CL&P layer that was absent from the first external environment.
   The missing XPYN-CT-CT-CT and XPYN-CT-CT-HC classes required documented
   analogue transfer and QM assessment. OPLS-AA/CL&P junction parameters and
   any LigParGen, ACPYPE, or QM fallback still require explicit per-parameter
   provenance and validation.
5. RESP command semantics are confusing. Running one requested model reports
   aggregate uncovered atoms and `production_ready=false`, although the model
   itself can have completed correctly. Large branch models are expensive and
   the CLI needs separate model-level and package-level status, cost estimates,
   resumable manifests, and explicit reporting of the gas-phase B3LYP basis-set
   policy and constrained-L2 charge projection.
6. Stage reuse is not transaction-safe. Reusing a run directory can mix stale
   selector, counterion, topology, and QC audits with newly generated files.
   Every stage needs input fingerprints, output hashes, a clear reused/rebuilt
   state, and atomic manifest replacement. Completed annealing checkpoints may
   be reused only when their provenance matches.
7. Structural construction still starts from a severe raw geometry: 6054 bond
   failures and 253 piercings in this run. The validated cleanup recovered it,
   but reaction placement should reduce this damage before relying on the
   expensive make-dry/LAMMPS and repair stages. Ring pushing is also
   non-monotonic: it reduced piercings but temporarily introduced 158 bond
   failures.
8. Counterion placement was inconsistently integrated. A direct path attempted
   only 0.35 nm and stopped at 236/240 ions, whereas the validated v5 path used
   a clearance fallback and succeeded at 0.30 nm. The common implementation is
   now reused, but placement policy, attempt history, neutrality, and current
   structure identity must remain one atomic audited stage.
9. Improper and intermediate-topology handling remain delicate. One run crashed
   because an improper quartet had no graph-defined center. LAMMPS also emitted
   inconsistent-image warnings, and the exact representation of impropers in
   the soft intermediate needs an explicit coverage audit even though final
   GROMACS QC passed.
10. Runtime behavior is unnecessarily opaque and partly duplicated. The
    selector ran twice, long Python stages had little progress reporting, and
    failures often returned only `accepted=false` plus an audit path. GROMACS
    restart segmentation produced many part files, and the observed LAMMPS
    invocation did not make its requested MPI parallelism obvious.
11. The selected output is not a standalone package. Its `topol.top` contains
    absolute includes into the run's `generated_forcefield` directory, while
    `make_membrane_crosslinked/` does not contain that force-field directory.
    Packaging must copy all dependencies and use relative includes, followed by
    a clean-directory `grompp` portability test.
12. Production evidence is still limited. This run requested only one successful
    candidate, so Pareto selection was effectively trivial. Multiple independent
    candidates, replicate systems, physical-property validation, and sensitivity
    tests for charge and fallback parameters are still required. Passing geometry
    and topology QC proves runnability, not force-field accuracy.

Priority order: first make environment resolution, force-field preflight,
stage manifests, historical-script dependencies, and final packaging robust;
then reduce raw structural damage and improve progress/runtime behavior; finally
perform replicate and physical-property validation.

### 2026-08-28: uniformity assessment of the selected 181 adipate membrane

The selected post-annealing membrane is highly uniform in polymer mass/atom
density at the currently audited length scales. Across a 5 x 5 xy grid, polymer
atom counts range from 1223 to 1346 with CV 0.02459; across an 8 x 8 grid they
range from 467 to 549 with CV 0.03851. The local 5-95% thickness ranges from
12.6291 to 13.6739 nm with CV 0.02010, the in-plane covariance ratio is 1.01774,
and top/bottom population imbalance is 0.00229.

The network topology is also deliberately balanced: every chain supplies 24
crosslink endpoints, every one of the 45 possible inter-chain pairs is used,
each chain is connected to all nine partner chains, and individual chain-pair
counts range from one to five. Endpoint z-bin populations are 39-41.

Crosslink-center spatial uniformity is acceptable rather than exceptional. All
25 cells of the 5 x 5 xy grid are occupied, with 2-8 crosslinkers per cell and
CV 0.36324 (hard limit 0.40). At 8 x 8 resolution, 51 of 64 cells are occupied
and CV is 0.70238; with only 120 crosslinkers this finer-grid sparsity is partly
statistical. The ten membrane-relative z bins contain 8-17 crosslinkers, with CV
0.22048. The 5-95% polymer slab is 13.07505 nm inside a 16.91 nm z box, leaving
about 3.835 nm total outside that percentile slab.

The reported `chain_com_inplane_ratio=5.47` is not a reliable standalone gate:
the current QC infers ten chains by splitting sorted residue numbers after
crosslinking, while the GRO does not retain an authoritative original-chain ID.
It should be replaced by a provenance-preserving chain mapping before it is used
as evidence of chain-level clustering. Overall, this candidate passes the
defined uniformity gates and has excellent polymer-density/thickness uniformity,
but one candidate and one final frame are insufficient for a production claim;
independent candidates and trajectory-averaged density profiles are still needed.

The current membrane uniformity is accepted as adequate for continuing workflow
development. Work now returns to the external-terminal issues, in this order:
unify environment and entry-point resolution; enforce atom-typing and bonded
coverage gates before RESP; make stage reuse fingerprinted and transaction-safe;
remove runtime dependencies on historical folders and hard-coded interpreters;
and produce a standalone final package with relative force-field includes and a
clean-directory GROMACS validation. Progress reporting and runtime duplication
are secondary improvements after these correctness and portability items.

### 2026-08-28: new active mainline and environment identity gate

Further development moved to `xpoly_mainline_20260828/`; the validated
`xpoly_mainline_20260718/` source and historical runs remain regression inputs.
The new source-only development tree excludes `runs/`, caches, egg-info, and
build output, retains the frozen regression baseline, and starts at package
version `0.2.0.dev0`.

A new `xpoly-mainline doctor` command reports the imported source root and
version, installed distribution version, Python/conda identity, package origins,
external executable paths, CPU affinity, modules, and GPU visibility. Profiles
cover core, typing, RESP, dry2d, and full workflows; `--strict` converts source
identity warnings into failure. This immediately detected two simultaneous
editable installations: distribution metadata reported `0.2.0.dev0` while
Python still imported `0.1.0` from `xpoly_mainline_20260718`. Both editable
installations were removed through pip and only the new tree was reinstalled.
The active `.conda_xpoly` environment now has one `0.2.0.dev0` finder, both
module and console-script invocations import `xpoly_mainline_20260828`, and the
strict core doctor passes with zero failures and zero warnings.

The project metadata now declares NumPy, SciPy, RDKit, Foyer, and ParmEd instead
of presenting an empty dependency list. The conda environment specification and
README were updated for the new development identity and offline-friendly
editable installation. ORCA, GROMACS, LAMMPS, MPI, and InterMol remain explicit
workflow-level external checks rather than being silently inferred from Python
package installation.

### 2026-08-28: verified inheritance of the validated workflow code

The new mainline was checked file by file against `xpoly_mainline_20260718`.
After excluding generated bytecode, the only Python source differences are the
version in `__init__.py`, the CLI registration for `doctor`, and the new
`doctor.py`; the only test addition is `test_doctor.py`. The complete `scripts/`,
`configs/`, and existing tests are otherwise inherited unchanged.

SHA-256 equality was explicitly confirmed for the validated integrated dry2d
driver, v5 balanced selector, PolyConf dry builder, make-dry InterMol/LAMMPS
cleanup, generalized membrane QC, 11 ns annealing and first-dry EM settings, CU
state typing, bonded coverage, RESP, force-field generation, graph-driven
impropers, and reaction application. Frozen baseline evidence is also identical.
Thus the new tree starts from the previously successful implementation rather
than recreating it. Historical runtime dependencies still used by that mature
implementation must subsequently be internalized behind xpoly-owned modules
with behavior-preserving regression tests; they must not be replaced ad hoc.

All source changes made during the external-terminal 181 adipate debugging are
present in the migrated tree. Confirmed examples include the mandatory
pre-RESP bonded-coverage gate and the dry2d coverage recheck; bundled CL&P
pyridinium typing and the documented-analogue XPYN-CT-CT-CT and
XPYN-CT-CT-HC RB terms; scope-aware no-op handling for junction-local QM models
on uncrosslinked topologies; the PolyConf-derived uncrosslinked packing path;
and the validated chloride clearances `(0.35, 0.30, 0.10, 0.001)` with lifecycle
audits. The revised gas-phase RESP protocol is also retained: B3LYP
Opt/Freq with 6-31G(d,p) for neutral/cation-only models or 6-31+G(d,p) when a
formal negative center is present, followed by B3LYP/6-311++G(d,p) RESP.

The migration intentionally distinguishes reusable implementation from
run-specific evidence. Completed ORCA outputs, generated 181 adipate force-field
files, fitted/audited package artifacts, annealing trajectories, and the selected
membrane were not copied into the source package; they remain under
`../run_xpoly/181_adipate_b3lyp_v2/` and
`../run_xpoly/181_adipate_b3lyp_v2_dry2d_scopefix_20260828/`. The successful
completion audit still exists and reports `accepted=true`. Any run-specific
parameter that cannot be regenerated from source plus declared input must be
identified and promoted into a provenance-tracked reusable data layer before the
new mainline is considered portable.

### 2026-08-28: conda-forge CUDA GROMACS option

The current conda-forge Linux x86-64 package set explicitly provides CUDA
GROMACS builds, including GROMACS 2026.3 `nompi_cuda` and
`mpi_openmpi_cuda` variants. Therefore xpoly does not inherently need a host
module GROMACS installation. For its current single-node, one-GPU and OpenMP
workflow, the preferred portable variant is `nompi_cuda`; the external-MPI
variant is relevant mainly to multi-rank or multi-node execution.

The GPU build must be selected explicitly, for example with the quoted conda
match specification `gromacs=2026.3=nompi_cuda_*`, because an unconstrained
`conda install gromacs` may resolve to the smaller CPU build. The NVIDIA kernel
driver remains a host responsibility and cannot be installed by conda. On a
login node where conda cannot detect the `__cuda` virtual package, an
appropriately chosen `CONDA_OVERRIDE_CUDA` may be needed for solving, but it
must match what the installed NVIDIA driver can support rather than being set
blindly.

xpoly should support both an optional conda CUDA environment and a site-provided
GPU GROMACS module. `doctor` must record `which gmx`, `gmx --version`, CUDA
support, and actual GPU visibility so the two installations cannot be mixed
silently. The conda build improves portability; a cluster module or locally
compiled build may remain faster when tuned for the site's CPU, GPU, MPI, and
network stack.

References:
- https://anaconda.org/conda-forge/gromacs/files
- https://github.com/conda-forge/gromacs-feedstock
- https://manual.gromacs.org/documentation/current/install-guide/index.html
- https://github.com/conda-forge/cuda-feedstock/blob/main/recipe/doc/end_user_run_guide.md

The installation responsibility boundary is now explicit: users or system
administrators provide a working NVIDIA kernel driver, while xpoly verifies it
through `nvidia-smi` and a real GROMACS CUDA probe. xpoly must not attempt to
install or modify the host driver.

Standard `pip install xpoly` cannot express a dependency on a conda build such
as `gromacs=2026.3=nompi_cuda_*`; pip resolves Python distributions from Python
package indexes and must not invoke conda from a package installation hook. The
reliable GPU installation target is therefore a small set of explicit conda
environment YAML files consumed by mamba, followed by a pip installation of
xpoly. A future conda-forge xpoly package could provide a more direct managed
installation command. The plain pip
path remains valid for the Python package and uses `doctor` to accept a user- or
site-provided GROMACS executable. An optional post-install `xpoly bootstrap`
command may later create a sidecar conda environment when micromamba/mamba is
available, but it must be explicit rather than a hidden pip side effect.

The dependency installation order is consequently fixed as follows. First,
the host administrator installs a compatible NVIDIA kernel driver. Second, the
user creates the xpoly environment from `environment-gpu-nvidia.yml`; conda or
mamba installs the CUDA user-space runtime selected by the solver together with
the explicitly requested `gromacs=2026.3=nompi_cuda_*` build and the remaining
non-Python dependencies. Third, pip installs xpoly itself into that environment.
The `nompi_cuda` variant is the intended single-node build without external MPI
and is compatible with xpoly's current `gmx mdrun -ntmpi 1 -ntomp N` execution
model; `mpi_openmpi_cuda` should be a separate HPC profile rather than the
default. Installation success is not established merely by package resolution:
`xpoly-mainline doctor` must check the selected executable, reported CUDA
support, GPU visibility, and eventually a minimal GPU-offloaded `mdrun` probe.

Implementation now follows this design in the 20260828 mainline, with one
necessary dependency split discovered by a real conda dry-run. The current
Python 3.11 LAMMPS 2025.07.22 builds require NumPy 2.4.6 or newer, whereas
Foyer 1.1.0 requires NumPy below 2.3. These constraints make a single honest
environment unsatisfiable. `environment-gpu-nvidia.yml` therefore installs the
conda-forge `nompi_cuda` GROMACS build, InterMol, Foyer, and xpoly's Python
stack, while `environment-lammps.yml` installs CPU/OpenMPI LAMMPS and its
matching launcher in a sibling `xpoly-lammps` sidecar. Both engines still come
from reproducible YAML-managed conda environments.

Runtime resolution is centralized and prefers explicit CLI overrides,
`XPOLY_*` variables, the managed LAMMPS sidecar, the active conda environment,
and finally `PATH`, in that order. `dry2d-build` propagates the resolved
GROMACS executable through first relaxation, topology generation, cleanup,
neutral final EM, and formal annealing; it also records
`runtime_executables_audit.json`. The cleanup wrapper no longer defaults to the
historical `.conda_lammps_cpu` environment or the 20260718 script path. A mixed
or prefix-mismatched managed LAMMPS/`mpiexec` pair is rejected before cleanup,
while expert overrides and coherent site-module installations remain
supported. Focused tests, package compilation, the core doctor CLI probe, and
the full test suite passed (`176 passed`). The post-split online conda dry-run
was not completed because conda-forge metadata retrieval stalled on the current
network; this remains an installation verification item rather than a code-test
failure.

The final portability audit also removed active runtime dependencies on the
20260718 source tree: the default dry2d run root, validated first-dry MDP files,
and generalized dry-membrane QC entry point are now resolved from the current
20260828 mainline. The large 181/271/361 packages under 20260718 remain explicit
reference-only regression inputs and are not used by a normal
`dry2d-build --package-dir ...` invocation. A regression test now guards these
current-mainline asset paths. After this correction the focused runtime/doctor
tests passed (`12 passed`) and the complete suite passed (`177 passed`).

This change makes source-directory and editable installations use the managed
GROMACS/LAMMPS environments reliably. It does not yet claim that a standalone
wheel contains every historical force-field and regression asset used by all
legacy commands; those larger data-packaging boundaries should be handled as a
separate release-engineering task rather than hidden inside this runtime change.

The Foyer/LAMMPS NumPy constraint conflict is not considered fatal for the
current xpoly architecture. xpoly imports Foyer and InterMol in the main Python
process, but invokes LAMMPS as a standalone executable through its matching
OpenMPI launcher; it does not import the LAMMPS Python module. The two programs
therefore do not need to share one NumPy ABI. Keeping LAMMPS and `mpiexec` in a
coherent sidecar environment isolates the incompatible Python dependency while
preserving one-command workflow execution and executable provenance auditing.
The conflict would become important if xpoly later imported LAMMPS directly as
a Python library, embedded LAMMPS in-process, or passed Python objects between
the two environments. Such a design would require revisiting package versions
or moving that integration behind a subprocess/RPC boundary.

`mamba env create -f <environment.yml>` is both the environment declaration
and creation step. The YAML file specifies the environment name, channels,
direct package requirements, versions, and build variants. Mamba reads that
declaration, solves the complete transitive dependency graph, downloads the
selected packages, and creates the named conda environment. In the current
layout, `environment-gpu-nvidia.yml` creates `xpoly-gpu`, while
`environment-lammps.yml` independently creates `xpoly-lammps`; the latter is
then auto-discovered as the managed sidecar when `xpoly-gpu` is active.

For end users, both `mamba env create` commands are first-install operations,
not commands that must be repeated for every xpoly run. After the two named
environments exist, normal use activates only `xpoly-gpu`; xpoly discovers the
`xpoly-lammps` sibling automatically. The source installation of xpoly and the
`doctor` verification follow environment creation. Existing environments
should later be maintained with `mamba env update -f ... --prune` rather than
re-created blindly.

An observed shell prompt showed `(.conda_xpoly_test)` in newly opened terminals.
Inspection of the startup files found no command that activates that project
environment: `~/.bashrc` explicitly activates `base`, Conda's global automatic
base activation is disabled, and the workspace has no `.envrc`. In the inspected
shell, `CONDA_PREFIX` and `CONDA_DEFAULT_ENV` identified `base` while the inherited
`CONDA_PROMPT_MODIFIER` still contained `.conda_xpoly_test`. The prompt text can
therefore be stale and must not be used as the sole environment check. Users
should inspect `CONDA_PREFIX`, `CONDA_DEFAULT_ENV`, and `command -v python`.
If those values really point to the project environment, likely sources include
terminal-session restoration or an IDE Python extension that activates its
selected interpreter after shell startup; those should be disabled separately
rather than changing xpoly's environment files.

The user's direct terminal check confirmed the stale-prompt diagnosis:
`CONDA_DEFAULT_ENV=base`, `CONDA_PREFIX` was the Miniconda base prefix, and
`command -v python` resolved to the base interpreter even though the visible
prompt still began with `(.conda_xpoly_test)`. This is cosmetic shell state and
does not affect dependency resolution or xpoly executable selection. A
deactivate/reactivate cycle should rebuild Conda's prompt; if a terminal manager
restores the old prompt afterward, session restoration should be disabled or
the affected terminal session recreated.

Further inspection identified the exact cause: the Miniconda installation-level
file `/home/terry/Desktop/Software/miniconda3/.condarc` contained the literal
setting `env_prompt: '(.conda_xpoly_test) '`. Conda was therefore behaving as
configured and assigning that same prompt label to every activated environment,
including `base`. The recommended user-level override is
`conda config --set env_prompt '({name}) '`, followed by reactivation. `{name}`
shows only the basename for both named environments and path-based environments,
avoiding both the stale fixed label and an overly long absolute-prefix prompt.

Testing the `{name}` override showed the base environment as `(miniconda3)`
because `{name}` is literally the basename of the base prefix directory. For the
planned named `xpoly-gpu`/`xpoly-lammps` installation, Conda's default
`({default_env}) ` template is preferable: it displays `(base)` for the base
environment and the registered environment name for named environments. Its
tradeoff is that an environment activated only by an arbitrary filesystem
prefix may display that prefix rather than only its basename.

The prompt was restored successfully with `env_prompt: '({default_env}) '`, so
the shell again reports `(base)` consistently with the active prefix. Before
starting the new xpoly installation, the host was checked for Mamba: both xpoly
environment YAML files were present, the existing historical environments were
untouched, but no `mamba` executable was available. The installation can use
the equivalent `conda env create -f ...` commands; Mamba is an optional faster
solver frontend, not a functional requirement of xpoly.

LAMMPS GPU acceleration was reconsidered before creating the new sidecar. The
user's recollection is correct: a LAMMPS executable compiled with accelerator
packages can still run ordinary CPU styles by default and can select accelerated
styles at launch, for example the GPU package through `-sf gpu` or CUDA KOKKOS
through `-k on g 1 -sf kk`. This capability is compile-time dependent; a CPU-only
binary cannot be converted into a GPU binary by launch flags. The current xpoly
cleanup's `pair_style soft` has official `soft/gpu`, `soft/kk`, and `soft/omp`
variants, so it is technically eligible for acceleration.

Conda-forge currently publishes Linux x86-64 CUDA/OpenMPI LAMMPS builds,
including a Python 3.11 CUDA 12.9 variant for LAMMPS 2025.07.22. An out-of-sandbox
host probe found an NVIDIA GeForce RTX 4080 SUPER with driver 580.105.08 and
compute capability 8.9, so the host is a plausible target for that build. The
YAML has not yet been changed: for the approximately 25k-atom cleanup systems,
GPU launch and host/device-transfer overhead may outweigh acceleration, and the
existing eight-MPI-rank CPU invocation is not automatically the right GPU
layout. The rigorous next step is to install a CUDA-capable sidecar, verify its
compiled styles with `lmp -h`, and benchmark the same deterministic soft-cleanup
input in plain CPU mode and one-GPU mode before choosing xpoly's default.

The CUDA-capable LAMMPS sidecar has now been integrated into the 20260828
mainline. `environment-lammps.yml` selects the conda-forge
`lammps=2025.07.22=cuda129_py311*_mpi_openmpi_*` build, OpenMPI 5, and CUDA
12.9. The same executable remains usable for CPU execution. A separate
`environment-lammps-cpu.yml` provides an explicit CPU-only fallback without
changing xpoly's runtime interface. Both sidecars retain the name
`xpoly-lammps`, so users install exactly one of them and the active `xpoly-gpu`
environment discovers it automatically.

xpoly no longer assumes that a binary named `lmp` is GPU-capable. Before the
expensive formal InterMol/LAMMPS soft-NPT stage, it parses `lmp -h`, checks the
installed GPU/KOKKOS packages and `soft/gpu` or `soft/kk` styles, verifies GPU
visibility with `nvidia-smi`, and writes the complete capability and selection
record to the runtime and LAMMPS-stage audits. The new default
`--lammps-acceleration auto` prefers the GPU package, then KOKKOS-CUDA, then
CPU. A one-GPU launch uses one MPI rank; CPU fallback preserves the validated
eight-rank OpenMPI launch. Explicit `cpu`, `gpu`, and `kokkos` modes are also
available. If an automatically selected accelerator exits unsuccessfully, the
formal stage retries once on CPU and records both commands and return codes;
an explicit accelerator request remains a hard gate.

The GPU main environment initially had an unsatisfiable current-package
combination: RDKit 2026.03.4 required a newer `krb5` than the selected CUDA
GROMACS dependency permitted. Pinning RDKit to 2025.03.6 resolved this while
remaining compatible with Foyer 1.1.0. `nodefaults` was added so installation
does not silently mix conda-forge and the default channel. Real online Conda
dry-runs now solve both files successfully: the main environment resolves to
GROMACS 2026.3 `nompi_cuda`, and the sidecar resolves exactly to LAMMPS
2025.07.22 CUDA 12.9/OpenMPI. The CUDA GROMACS solve currently pulls a large
CUDA toolkit dependency set, so first installation is convenient but not
small; the NVIDIA kernel driver remains the host administrator's responsibility.

The code-level capability-selection, doctor, CLI, environment, and cleanup
tests passed, followed by the complete mainline regression suite (`182
passed`, including the automatic GPU-runtime-to-CPU retry audit). A real
CPU-only historical LAMMPS probe was also classified correctly
as CPU mode. The remaining performance question is empirical rather than an
installation blocker: after creating the new sidecar, the same deterministic
soft-NPT input should be benchmarked in CPU and GPU modes before making claims
about speedup for approximately 25,000-atom membrane systems.

The possibility of merging CUDA GROMACS, Foyer, and CUDA LAMMPS back into one
conda environment was re-evaluated against the live conda-forge metadata rather
than inferred from the earlier solve. The unified dry-run remains
unsatisfiable. The current and latest conda-forge Foyer release is 1.1.0 and
requires `numpy >=2.0,<2.3`, while the selected Python 3.11 CUDA 12.9/OpenMPI
LAMMPS build requires `numpy >=2.4.6,<3.0a0`. These intervals do not overlap.
Removing the explicit Foyer version does not help because 1.1.0 is still the
latest release; that solve additionally exposed a `krb5` boundary between the
CUDA GROMACS toolkit stack (`krb5 <1.22`) and current LAMMPS/libcurl
(`krb5 >=1.22.2`).

Official conda-forge metadata for the older LAMMPS 2024.08.29 CUDA builds was
also inspected. The Python 3.11 variants around the NumPy ABI transition
require either NumPy 1.x, NumPy >=2.3.1/2.3.2, or NumPy >=2.4.6; none provides
the Foyer-compatible 2.0-to-below-2.3 interval. Forcing one of these binaries
into the main environment without its declared dependencies would make the
installation superficially simpler but ABI-unsafe and unreproducible.
Therefore the two-environment subprocess boundary remains the correct current
design. It is operationally one workflow: users activate only `xpoly-gpu`, and
xpoly automatically resolves `lmp` and its matching `mpiexec` from the sibling
`xpoly-lammps` environment.

This decision also preserves an earlier observed atom-typing regression. In
the PHEMA-EGDMA work, the same chemical package initially produced unresolved
Foyer assignments when it ran through the base Python/older Foyer-XML
environment, then passed when rerun with the controlled `.conda_xpoly`
environment containing Foyer 1.1.0. Because both the package version and XML
provenance differed, that observation should not be reduced to a version-only
claim; nevertheless it is direct project evidence that Foyer/typing provenance
must be pinned and audited. The main environment therefore keeps the current
latest `foyer=1.1.0`, while the LAMMPS executable and its incompatible NumPy ABI
remain isolated in the subprocess sidecar.

Conda does not provide a child-environment inheritance model. Every named or
`--prefix` environment is an independent prefix with its own dependency graph;
placing one prefix physically inside another does not make it inherit the
parent's Python packages or shared libraries. Such physical nesting would not
resolve the Foyer/LAMMPS NumPy conflict and would make removal, relocation, and
runtime provenance more fragile. The appropriate analogue for xpoly is the
current sibling sidecar layout: `xpoly-gpu` and `xpoly-lammps` are independent
environments under the same Conda environment root, while xpoly launches the
sidecar executable by resolved absolute path. A future bootstrap command can
create/update both environments together, but that would be installation
orchestration rather than a true Conda subenvironment.

A broader LAMMPS distribution search was performed after the concern that
repeated GROMACS/LAMMPS cleanup rounds might require repeated environment
switching. They do not: xpoly remains in `xpoly-gpu` and invokes the sidecar's
resolved `lmp`/`mpiexec` paths as subprocesses. There is no activation command
inside the loop, so switching engines is a process launch, not a Conda
environment transition.

The conda-forge Linux CUDA and CPU builds from LAMMPS 2023.11.21, 2024.02.07,
2024.04.17, 2024.06.27, 2024.08.29, and 2025.07.22 were screened from official
package metadata. For Python 3.11, their NumPy ABI requirements progress from
`numpy <2.0` to `numpy >=2.3.1` and then `numpy >=2.4.6`; no available build
falls inside Foyer 1.1.0's `numpy >=2.0,<2.3` interval. CPU, nompi, MPICH, and
OpenMPI variants show the same ABI transition, so changing only the accelerator
or MPI variant does not produce a clean unified Conda solution.

The current PyPI package named `lammps` was also examined. Its wheel metadata
does not depend on NumPy and it exposes an `lmp` command, so it could coexist in
the main environment. However, its own repository labels the wheels unofficial;
the build uses LAMMPS's `most.cmake` preset, which includes EXTRA-PAIR and
OPENMP but not GPU or KOKKOS. It is therefore a plausible optional, single-env
CPU fallback, not a replacement for the CUDA production sidecar. Distribution
packages are generally CPU-oriented, while Spack/source builds can produce a
GPU executable-only installation but add compiler, CUDA-architecture, and
build-time burdens. A future xpoly-hosted executable-only CUDA LAMMPS package
could remove the NumPy dependency and permit one environment, but it would need
per-platform builds, checksums, accelerator regression tests, and release
maintenance. Until then, the CUDA conda sidecar gives the best combination of
reproducibility, GPU support, and unattended runtime behavior.

The user accepted this as the current installation architecture: `xpoly-gpu`
owns Foyer, RDKit, InterMol, CUDA GROMACS, and xpoly; `xpoly-lammps` owns CUDA
LAMMPS and its coherent OpenMPI launcher. Users activate only `xpoly-gpu`, and
xpoly resolves and manages both executable sources automatically. This is now
the baseline for installation documentation, doctor gates, runtime provenance,
and future regression work. It must not be replaced by a downgraded Foyer,
dependency-forced LAMMPS installation, or unofficial CPU wheel merely to claim
a single Conda prefix.

The immediate deployment sequence was checked against the host's current Conda
environment list. Neither named target environment exists yet; only the
historical project-prefix `.conda_xpoly` and `.conda_lammps_cpu` environments
are present. The next step is therefore a clean creation of `xpoly-gpu` from
`environment-gpu-nvidia.yml`, followed by `xpoly-lammps` from
`environment-lammps.yml`, editable installation of the current 20260828 source
into `xpoly-gpu`, and the strict `gpu-dry2d` doctor gate. The historical
environments must remain untouched as regression/runtime fallback evidence.

The first real creation of `xpoly-gpu` was observed to be slow but healthy.
The installation log continued to grow over an eight-second check and Conda's
package cache contained actively growing `.partial` files, so this was network
download progress rather than a stalled solver. The selected CUDA GROMACS
dependency brings several large packages, including approximately 446 MB
libcublas, 319 MB Nsight Compute, 200 MB-class libcusparse/libcusolver, and a
167 MB libnpp archive. A multi-gigabyte first download is therefore expected.
These archives are stored in Conda's shared package cache and can be reused by
subsequent compatible environment operations. The active installation should
not be interrupted merely because progress is slow.

That initial recommendation was superseded after treating download size as a
user-facing defect. Conda-forge metadata showed that GROMACS 2023.3 through
2024.4 CUDA builds use the compact `cudatoolkit` runtime, while GROMACS 2025.4
and 2026.3 require the complete CUDA 12.9 toolkit, including Nsight and
development components. GROMACS 2024.4 is already the version exercised by the
xpoly membrane workflows. A real solve passed for Foyer 1.1.0, NumPy 2.2.6,
RDKit 2025.03.6, `gromacs=2024.4=nompi_cuda_*`, and `cudatoolkit=11.8`. The
principal CUDA runtime archive is approximately 682 MB and avoids the several
multi-hundred-megabyte development/Nsight downloads.

`environment-gpu-nvidia.yml` now defines this lighter validated default. The
previous GROMACS 2026.3/full CUDA 12.9 configuration remains available as the
explicit opt-in `environment-gpu-nvidia-latest.yml`, which creates
`xpoly-gpu-latest`. The formal default YAML passed an online Conda dry-run and
the complete xpoly suite still passed (`182 passed`). An already-running Conda
command retains the dependency plan read at startup, so the old large download
must be interrupted once and restarted with the same command to consume the
new YAML. At the last check, `xpoly-gpu` had not yet been created, so no
environment removal was needed.

The possible use of OpenMM as an alternative simulation backend was discussed.
GROMACS provides an official Python package, `gmxapi`, but it does not provide a
standalone pure-Python implementation of GROMACS command-line tools. Official
documentation states that `gmxapi` is installed after GROMACS and is tied to a
specific GROMACS installation; its generic `commandline_operation` launches an
external executable. Consequently, `gmxapi` can improve Python orchestration,
logging, and workflow composition, but it cannot make `pdb2gmx` available on a
machine where the GROMACS executable, support library, and `share/gromacs/top`
force-field data are absent.

OpenMM remains useful after topology construction. Its `GromacsTopFile` parser
can construct an OpenMM `System` from a GROMACS `.top`, and `GromacsGroFile`
loads `.gro` coordinates. A sound future architecture is therefore to keep
`pdb2gmx`, `specbond.dat`, and preferably `grompp` as the chemistry/topology and
parameter-validation gate, while allowing GROMACS or OpenMM as selectable EM,
annealing, and MD backends. This can reduce the role of GROMACS at run time, but
does not remove the current topology-stage dependency. Reimplementing
`pdb2gmx` behavior inside xpoly would require reproducing RTP/HDB/specbond,
terminal-state, atom-renaming, bonded-generation, and force-field search
semantics and is not currently justified. A lightweight conda-forge CUDA
GROMACS runtime remains the practical installation solution.

During the first attempt to create the revised lightweight `xpoly-gpu`
environment, Conda reported `IncompleteRead` while downloading a large archive
and then printed a terminal `done` from its progress renderer. This was not a
successful environment transaction: `xpoly-gpu` was absent from both
`conda env list` and the named-environment directory. The interruption occurred
before environment creation and did not damage an existing environment. Future
installation instructions should not treat the final progress-renderer word as
success; they should preserve the pipeline exit status and verify the named
environment plus key executables after creation. Retrying the same create
command is safe and can reuse completed archives in Conda's package cache.

The compact GROMACS pin was then refined from 2024.4 to 2024.5. Conda-forge's
`gromacs-2024.5-nompi_cuda_h5cb645a_0` is approximately 41.2 MB and explicitly
depends on `cudatoolkit >=11.8,<12`, so it is the newest available GROMACS patch
release that preserves the compact CUDA 11.8 runtime model. GROMACS 2025+
CUDA builds instead depend on the newer `cuda-toolkit` metapackage and pull a
substantially larger CUDA development/Nsight stack. The default
`environment-gpu-nvidia.yml` now pins `gromacs=2024.5=nompi_cuda_*` with
`cudatoolkit=11.8`; the separate latest/full profile remains unchanged. A real
Conda dry-run resolved the complete Foyer 1.1.0, NumPy 2.2.6, RDKit 2025.03.6,
InterMol 0.1.2, OpenMM 8.2.0, and GROMACS 2024.5 environment successfully, and
the full xpoly test suite remained green (`182 passed`).

Failed environment-creation attempts left 218.8 MiB of incomplete Conda
downloads, including obsolete CUDA 12.9/Nsight fragments and interrupted
GROMACS 2024.4/CUDA 11.8 downloads. All `.partial` files were removed after
confirming that no `xpoly-gpu` environment had been created. Completed package
archives that can be reused by the GROMACS 2024.5 solve were preserved, as were
older cache contents associated with existing Conda environments.

The possibility of avoiding the Conda CUDA runtime download by reusing host
software was evaluated. An NVIDIA kernel driver does not imply that a CUDA
Toolkit is installed: the driver provides the lower-level `libcuda` driver API,
whereas `nvcc`, CUDA runtime libraries, and libraries such as cuFFT belong to
the Toolkit. On the current host, `nvcc` is absent from the unmodified shell,
but EasyBuild exposes `CUDA/12.4.0`, `CUDA/12.4.1`, and, more importantly, an
already compiled `GROMACS/2024.4-foss-2023b-CUDA-12.4.0` module. That GROMACS
binary reports thread-MPI, OpenMP, CUDA GPU support, and cuFFT. Reusing the
site-provided GPU GROMACS can therefore eliminate both the GROMACS and CUDA
runtime downloads on this host.

The general installation design should be system-tools-first with a portable
fallback, rather than trying to satisfy a Conda GROMACS package by pointing it
at an arbitrary system CUDA directory. Conda still resolves package metadata
for `cudatoolkit`, and bypassing that dependency risks incompatible dynamic
libraries, RPATHs, and CUDA ABI assumptions. A future Python-only/system-tools
profile should accept a qualified `gmx` from an explicit path, `XPOLY_GMX`, or
`PATH` after a site module is loaded, and verify version, thread-MPI, and CUDA
support with `xpoly doctor`. If no qualified GPU GROMACS exists, the portable
`environment-gpu-nvidia.yml` profile remains the reproducible fallback. This
discussion did not yet change installation code.

The system-tools design was subsequently implemented. The new
`environment-system-gromacs.yml` omits GROMACS and `cudatoolkit`, while
`scripts/xpoly_module_gmx.sh` loads a configurable site GROMACS module only in
the `gmx` subprocess. This avoids the observed EasyBuild behavior in which a
GROMACS module's bundled Python path can shadow the active Conda interpreter.
Doctor gained `--allow-system-gmx`, which permits this audited system GROMACS
while retaining strict managed-sidecar checks for LAMMPS and `mpiexec`.

A full dry-run also exposed a residual dependency: Foyer/GMSO requires OpenMM,
and conda-forge does not provide a CUDA-free Linux x86-64 OpenMM build. The
system profile therefore still resolves `cuda-nvrtc` and `libcufft` (roughly
220 MiB combined), but avoids the approximately 682 MiB CUDA 11.8 runtime blob
and the GROMACS package. Bypassing OpenMM dependencies would make the Foyer
installation incomplete and was rejected. The system profile is a substantial
download reduction, not a zero-CUDA-download promise.

The current host's system GROMACS wrapper was executed successfully and
reported GROMACS 2024.4, thread-MPI, CUDA GPU support, and CUDA runtime 12.4.
The analogous site LAMMPS module was investigated to determine whether the
sidecar download could also be eliminated, but its `lmp -h` fails before
startup because `libfcs4fortran.so.0` is absent even though the ScaFaCoS module
adds its advertised library directory. No matching library file exists under
the installed ScaFaCoS prefix. The site LAMMPS is therefore not accepted as a
production dependency until the administrator repairs it. The currently
verified reduced-download architecture is system GPU GROMACS plus the
Python-only xpoly environment and a coherent Conda LAMMPS sidecar. All changes
passed the complete test suite (`183 passed`).

The installation policy was subsequently refined after clarifying the expected
state of a typical Linux GPU workstation. Conda and the NVIDIA driver are
treated as user/admin prerequisites. A CUDA Toolkit is also expected on many
machines, but GROMACS itself is much less likely to be installed. The default
xpoly installation now follows a strict host-tools-first cascade: first reuse
a qualified local or module-provided GROMACS; if none exists, discover a real
host CUDA Toolkit and compile GROMACS 2024.5 into the active Conda prefix; if
neither exists, stop with `cuda_toolkit_not_found` and require the user or
administrator to install or load CUDA. xpoly does not automatically install a
Conda CUDA Toolkit in the failure branch. The older portable CUDA YAML remains
available only as an explicit expert-operated contingency.

The new `bootstrap-gromacs` command implements this policy and writes every
candidate, rejection reason, decision, build command, and verification result
to JSON. System GROMACS acceptance requires a readable 2024.x-or-newer version,
CUDA GPU support, and thread-MPI. Discovery covers explicit paths, `XPOLY_GMX`,
`PATH`, and environment modules. CUDA discovery covers explicit roots,
`CUDAToolkit_ROOT`, `CUDA_HOME`, `CUDA_PATH`, `EBROOTCUDA`, `nvcc`, standard
installation roots, and modules. CUDA 11.0 is the GROMACS 2024.5 minimum;
CUDA 11.3 is rejected because of the documented compiler defect. A version
check is only a preliminary gate: the actual GROMACS CMake configure is the
authoritative compatibility test for the CUDA Toolkit and host compiler.

When compilation is needed, the official GROMACS 2024.5 source archive is
downloaded and checked against SHA256
`fecf06b186cddb942cfb42ee8da5f3eb2b9993e6acc0a2f18d14ac0b014424f3`.
The build explicitly selects CUDA, OpenMP, built-in thread-MPI, and Conda FFTW,
and installs to `$CONDA_PREFIX`, not a system directory. The new
`environment-gpu-host.yml` contains xpoly's Python stack plus CMake, Ninja,
FFTW, and pkg-config but no GROMACS and no complete CUDA Toolkit. Foyer's OpenMM
dependency still resolves a limited NVRTC/cuFFT runtime subset; this subset
does not contain `nvcc` and is not accepted as a Toolkit by the bootstrapper.

`scripts/install_xpoly_host_gpu.sh` now provides the user-facing entry point:
it creates or updates `xpoly-gpu`, installs the local xpoly source without
dependency re-resolution, then runs the audited GROMACS bootstrap. A
module-provided GROMACS is wrapped inside the Conda prefix so that the module is
loaded only for each GROMACS child process and cannot shadow xpoly's Python
stack. On the current host, the real probe selected
`GROMACS/2024.4-foss-2023b-CUDA-12.4.0` and verified CUDA plus thread-MPI, so it
correctly skipped both CUDA discovery and source compilation. The new Conda
host environment also passed a real dependency dry-run. Unit coverage includes
the accepted system-build path, CUDA 11.3 rejection, host-CUDA source-build
selection, no-CUDA blocking behavior, and the exact CUDA/thread-MPI CMake
options. The final complete test suite passed (`190 passed`).

One final runtime issue was addressed for the source-build branch. A GROMACS
binary compiled against a CUDA module may need that same module's dynamic
libraries after a new login. xpoly now installs a Conda activation record and
a child-process wrapper: module-based CUDA is loaded only around `gmx`, while a
filesystem CUDA root records `CUDA_HOME`, `CUDAToolkit_ROOT`, `PATH`, and
`LD_LIBRARY_PATH`. This retains the no-Python-shadowing property of the system
GROMACS wrapper. The complete suite remained green (`190 passed`).

Module-name case sensitivity was identified as another portability concern.
Executable discovery already searches the conventional lowercase `gmx` and
`gmx_mpi` names, but module collections may publish either `GROMACS` or
`gromacs`. Automatic module discovery now tries both case-sensitive names,
after explicit CLI and `XPOLY_GROMACS_MODULE` values. A separate
`--force-source-build` / `XPOLY_FORCE_GROMACS_SOURCE_BUILD=1` path was also
added so developers can test the host-CUDA GROMACS 2024.5 build on a machine
that already has a qualified GROMACS, without hiding executables, modifying
`MODULEPATH`, or overwriting the production Conda environment. A real read-only
probe on the current host skipped GROMACS, selected `CUDA/12.4.1`, and planned
`build_gromacs_2024.5_with_system_cuda`; the complete suite passed (`192
passed`).

### 2026-08-30: clean source-build deployment exposed multi-architecture CUDA layout

An external-terminal deployment deliberately forced the no-GROMACS branch with
`CUDA/12.4.1`. Conda environment creation and editable xpoly installation
succeeded, but GROMACS 2024.5 configuration stopped at legacy `FindCUDA` with
`CUDA_INCLUDE_DIRS` missing. The Toolkit was complete: this EasyBuild module
stores headers and libraries under `targets/x86_64-linux/include` and
`targets/x86_64-linux/lib`, rather than the older top-level `include` and
`lib64` layout.

The failed test environment, source/build cache, temporary archive, audit, and
console log were removed before retrying. The bootstrapper now resolves both
traditional and `targets/<arch>` CUDA layouts, exports `CUDA_INC_PATH` and
`CUDA_LIB_PATH` for GROMACS 2024.5's legacy CMake discovery, passes the resolved
Toolkit include/runtime paths explicitly, and records them in the bootstrap
audit. Missing development headers or runtime libraries now produce the direct
blocker `cuda_development_layout_incomplete`. The targeted tests passed (10),
and the complete suite passed (`193 passed`).

The next external retry reached source acquisition and exposed an independent
network robustness issue: `urlretrieve` received only 3,591,926 of 42,353,127
bytes and raised `ContentTooShortError`. This was not a CUDA or CMake failure.
The existing bootstrap downloader now retains its `.partial` file, requests the
remaining bytes with HTTP Range, falls back safely when a server ignores Range,
retries interrupted transfers up to five times with bounded backoff, and only
promotes the archive after the existing SHA256 check passes. The implementation
remains inside the original bootstrap module; no alternate installer was added.
Download-resume coverage passed, and the complete suite passed (`194 passed`).

After the verified source download, the current host exposed a site-module
packaging distinction. `CUDA/12.4.1` contains nvcc, headers, and versioned CUDA
runtime/cuFFT files, but omits the unversioned development-library links needed
by both GROMACS 2024.5's legacy `FindCUDA` and its optional nblib
`FindCUDAToolkit` path. In contrast, `CUDA/12.4.0` is the Toolkit used by the
site's validated GROMACS 2024.4 module and contains the required development
links. A full clean CMake configure of GROMACS 2024.5 against CUDA 12.4.0 passed
with the default nblib configuration (`returncode=0`). The correct host-build
action on this machine is therefore to use `CUDA/12.4.0`, not to synthesize
missing system-library links for the incomplete 12.4.1 module. The Conda
environment remains responsible for xpoly, CMake, FFTW, and Python dependencies;
only GROMACS itself is built from its verified official source in this host-CUDA
installation mode.

The clean host-CUDA deployment subsequently succeeded with the validated
`CUDA/12.4.0` module. GROMACS 2024.5 configuration, 16-way compilation, and
installation all returned zero. The installed binary reports CUDA GPU support,
thread-MPI, OpenMP, AVX2_256, cuFFT, CUDA compiler 12.4.99, and CUDA runtime
12.40. The generated `xpoly-cuda-module-gmx` wrapper also runs successfully
without requiring the user to load CUDA manually. This establishes installation
and dynamic-library resolution; an actual small GPU `mdrun` remains a separate
runtime smoke test.

### 2026-08-30: one-command installation now includes the LAMMPS sidecar

For user-facing installation, requiring a second manual environment command was
unnecessary friction. `scripts/install_xpoly_host_gpu.sh` now creates or updates
both managed environments in one invocation: the selected xpoly main environment
contains xpoly and the bootstrapped GROMACS, while the fixed sibling
`xpoly-lammps` contains CUDA/OpenMPI LAMMPS and its matching `mpiexec`. The
dependency split remains intact, so Foyer's NumPy constraint is not mixed with
the LAMMPS package's newer NumPy requirement. Users activate only the main
environment; runtime resolution continues to call absolute sidecar paths.

The installer probes `lmp` and `mpiexec` through the sidecar and writes a
managed dry2d doctor audit after installation. `XPOLY_SKIP_LAMMPS=1` is an
explicit typing/QM-only opt-out, and `XPOLY_LAMMPS_ENV_FILE` can select the CPU
sidecar definition without changing the resolver-visible `xpoly-lammps` name.

The first real one-command sidecar creation exposed that conda-forge's
`cuda-version=12.9` package is only a solver constraint: it did not install
`libcudart.so.12`, although the selected CUDA LAMMPS executable links that
library. The environment definition now explicitly includes
`cuda-cudart=12.9`. This keeps the NVIDIA kernel driver host-provided while
making the user-space CUDA Runtime required by LAMMPS reproducible inside the
sidecar. The installer probe correctly stopped before reporting readiness when
the library was absent.

### 2026-08-30: revised 181 adipate linker input

The revised linker input
`[*:1]CCOCCOCCOC(=O)CCCC(=O)OCCOCCOCC[*:2]` parses as a neutral, symmetric
two-port molecule. Each mapped port is adjacent to a valid terminal `CH2`, so
reaction with the two pyridinium branching nitrogens produces
`N+-CH2-CH2-O-...-O-CH2-CH2-N+`. In the current CLI,
`--crosslinker-charge 2` is correctly interpreted as the target charge of the
retained branch-A + linker + branch-B product, not the isolated neutral linker.
This revised chemistry is distinct from the older epoxide-opening product with
`N+-CH2-CH(OH)-O` junctions and must only be used when the intended reacted
structure is the non-hydroxylated terminal-ether junction.

The pre-RESP bonded-coverage gate for this revised linker correctly stopped at
359/360 resolved unique requirements. The sole missing term is the proper
torsion `XPYN-CT-CT-OS` at the new
`pyridinium-N+-CH2-CH2-O` junction (16 occurrences across the branch typing
contexts). The selected GROMACS OPLS-AA `ffbonded.itp` contains the identical
`X-CT-CT-OS` alcohol/ether rule expanded over its then-known terminal classes;
the corresponding rows are explicitly marked `From wildcard` and use RB
coefficients `2.87441 0.58158 2.09200 -5.54799 0 0`. `XPYN` was introduced by
xpoly after that static expansion and is consequently absent. The appropriate
general solution is an audited wildcard-class extension that materializes the
exact custom-class row in the generated force field, classified as
`native_gromacs_parameter / wildcard_class_extension`. Merely changing the
coverage result to accepted without writing the usable force-field row is not
acceptable.

### 2026-08-30: native GROMACS wildcard-family extension implemented

The bonded-parameter resolver now retains `ffbonded.itp` comments and
reconstructs parameter families from rows explicitly marked `From wildcard`.
Inference is conservative: at least three source rows must differ at exactly
one bonded-class position while their interaction kind, function, remaining
classes, and numerical parameters are identical. Families that imply multiple
parameter signatures for the same canonical wildcard pattern are audited as
conflicts and are not exposed to automatic resolution.

Coverage and package generation now share this resolver. When a new class such
as `XPYN` uses a recovered family, the coverage audit records
`native_gromacs_parameter / wildcard_class_extension`, including the matched
pattern and all supporting source lines. The final force-field packager reruns
the same coverage gate before modifying its output and writes only the required
new-class interactions as explicit `ffbonded.itp` rows. These rows have a
separate `wildcard_class_extension_audit.json`; they remain outside the
chemistry-specific/provisional overlay mechanism.

For `runs/181_adipate_b3lyp_v3`, the new resolver recovered the native
`X-CT-CT-OS` family from 17 GROMACS source rows and applied it to the 16
`XPYN-CT-CT-OS` occurrences. Its RB coefficients are
`2.87441 0.58158 2.09200 -5.54799 0 0`. The real pre-RESP gate consequently
improved from 359/360 to 360/360 resolved unique requirements, with no inferred
family conflicts. The complete test suite passed with 198 tests.

### 2026-08-30: one-command chemical input through RESP

Repeated manual invocation of CU-state typing, bonded-parameter coverage, and
RESP was identified as unnecessary user-facing friction. `copolymer-input` now
accepts the explicit `--auto-resp` alias `--run-through-resp`. After chemical
input is accepted, this option runs Foyer CU-neighborhood typing and projection,
the native GROMACS bonded-coverage gate, and ORCA opt/frequency/RESP in that
order. The pipeline is fail-closed: missing atom types, unresolved or ambiguous
bonded parameters, or failed ORCA/charge validation stop later stages.

The expensive behavior remains opt-in so a normal `copolymer-input` command can
still be used for rapid input validation without unexpectedly launching ORCA.
The default automatic RESP scheduling is one molecule at a time and up to 16
ORCA processes per molecule; users can set `--resp-max-parallel` and
`--resp-nprocs`. Progress and the exact blocking stage are written to
`copolymer_auto_resp_pipeline_audit.json`. Unit tests verify successful stage
ordering and that failed bonded coverage never invokes ORCA. The complete test
suite now passes with 201 tests.

Automatic RESP also enables strict model-level continuation. When the same
pipeline is restarted, an existing model is skipped only if its ORCA outputs
already satisfy normal termination, geometry convergence, completed and
accepted frequency analysis, and a present RESP table. Partial or failed models
remain selected for execution. The standalone RESP command exposes the same
behavior through `--resume-completed`.

### 2026-08-30: retry guidance for installation network failures

The host-GPU installer now distinguishes recognizable transient network errors
from compilation and dependency failures. Conda SSL/HTTP interruptions,
connection resets, DNS/time-out failures, incomplete downloads, and interrupted
GROMACS source retrievals produce an explicit bilingual message: wait until the
network is stable, then rerun the same installation command. A retry updates an
existing Conda environment instead of requiring deletion, and a verified
partial GROMACS source archive is resumed automatically. Installation is still
fail-closed and is not reported ready until the final strict doctor check passes.

### 2026-08-30: external ORCA MPI prerequisite in the automatic RESP pipeline

The first installed-environment run of `copolymer-input --auto-resp` passed
chemical input, Foyer typing with zero missing types, and all 360 unique bonded
requirements, then stopped before launching ORCA because `mpirun` was absent
from the invoking shell. ORCA remains an externally installed licensed program,
so xpoly must use its ABI-compatible MPI runtime rather than the separately
managed LAMMPS/OpenMPI sidecar. On the current host that prerequisite is loaded
with `module load OpenMPI/4.1.6-GCC-13.2.0`. The fail-closed stop prevented a
misconfigured parallel calculation; rerunning the same automatic command after
loading the module preserves a coherent pipeline audit.

### 2026-08-30: future Python-integrated QM backends

ORCA should remain a validated reference backend, but xpoly should not make its
RESP workflow depend permanently on an external licensed executable and a
specific MPI runtime. The proposed architecture is a backend-neutral interface
covering geometry optimization, frequency validation, ESP evaluation at
xpoly-defined grid points, and complete method/provenance metadata.

Psi4 is the preferred first alternative because its Python API directly exposes
optimization, frequencies, wavefunctions, and grid ESP values. OpenFF Recharge
can generate ESP data through Psi4 and implements RESP machinery, although its
production warning and xpoly's fragment-charge/equivalence constraints mean it
should initially be used as a component and cross-check rather than silently
replace the existing constrained projection.

PySCF with geomeTRIC is the preferred longer-term Python-native backend. It
supports DFT optimization, Hessians, and molecular electrostatic potentials;
GPU4PySCF offers GPU SCF, gradients, Hessians, and geometry optimization. It
requires more xpoly-side engineering to reproduce the exact ESP grid and RESP
protocol, so it should follow the Psi4 implementation. `tblite`/GFN2-xTB is a
strong optional pre-optimization and screening backend but is not classified as
a drop-in replacement for the final B3LYP ESP used by the production RESP
protocol. Backend promotion must be based on fixed cross-engine benchmarks of
geometry, frequencies, ESP values, constrained charges, dipole, and runtime.

NWChem is also retained as a possible later backend. It supports geometry
optimization, frequency calculations, ESP generation/fitting, and Python code
embedded in NWChem inputs. However, it remains an external executable with an
MPI-oriented runtime and a directive/database interface, so it does not remove
the deployment and parsing concerns as cleanly as Psi4 or PySCF. It is therefore
ranked as an interoperability backend rather than the first ORCA replacement.

For xpoly's typical 50--110 atom B3LYP optimization/frequency/ESP jobs, backend
selection is workload-specific rather than a universal speed ranking. ORCA
remains the mature CPU reference. Psi4 offers the shortest path to a robust
Python adapter and direct grid-ESP access, with competitive CPU performance but
no primary GPU advantage. CPU PySCF is highly programmable and competitive when
density fitting applies; GPU4PySCF has the strongest acceleration potential but
adds a CUDA/CuPy/cuTENSOR compatibility surface. NWChem is most compelling for
distributed-memory HPC scaling, while its MPI runtime and embedded-Python/input
model make single-node integration less attractive. `tblite` is orders cheaper
for pre-optimization, but is scientifically a different Hamiltonian and remains
outside the production B3LYP ESP tier.

Production runs may have 32 physical CPU cores available even though local
validation currently uses 16. Future RESP scheduling should therefore accept a
total physical-core budget rather than assigning one fixed process count to
every model. A large branch/crosslink model can use one 32-core allocation,
whereas independent small CU-state models may obtain better throughput as two
16-core or four 8-core jobs. The scheduler must also account for memory and
scratch-I/O limits and prevent oversubscription. This motivates a future
`--resp-total-cores` adaptive policy while retaining explicit per-model and
maximum-parallel overrides for reproducibility.

The resulting backend policy is deliberately staged. ORCA remains the current
production reference because its full xpoly Opt/Freq/ESP path is already
validated. Psi4 is the recommended first Python-integrated backend and a
candidate future CPU default after cross-engine parity tests. PySCF is the
long-term programmable backend, with GPU4PySCF offered as an optional accelerated
profile for large models. NWChem is reserved primarily for multi-node HPC and
independent validation. No backend becomes production-default solely from a
feature comparison; identical-method geometry, frequency, grid-ESP, constrained
charge, and runtime benchmarks must pass first.

ORCA cannot be treated as a public Conda dependency. Its official binary
installer is distributed through the registration-protected ORCA Forum under
FACCTs licensing, and no official conda-forge feedstock distributes the FACCTs
quantum-chemistry executable. Conda may manage an MPI/runtime environment around
a user-downloaded ORCA installation, or xpoly may register its path, but neither
xpoly nor a public Conda channel should download or redistribute ORCA itself.
Consequently a strict "Conda installs every dependency" profile should use
Psi4 or PySCF as its QM backend and retain ORCA as an optional external reference.

To preserve installation reliability, the future Conda-installable QM backend
should be isolated as an `xpoly-qm-psi4` sidecar, analogous to the managed
LAMMPS environment. Users activate only the main xpoly environment; xpoly calls
the sidecar worker through a structured, versioned request/result schema. This
avoids mixing Psi4's compiled dependency stack with Foyer, RDKit, CUDA GROMACS,
or LAMMPS dependencies while still allowing a single top-level installation
command. ORCA discovery remains optional, and backend capability/provenance must
be reported by `doctor` rather than inferred merely from an executable name.

GPU capability must be considered explicitly for the large branch/crosslink
RESP models, but it is not a binary package-name property. A normal Conda Psi4
installation remains a CPU backend for planning purposes. Psi4 1.11 has an
optional build-time GauXC GPU path for selected exact-exchange work, and Psi4
can interface to the separately licensed BrianQC library, but neither guarantees
that the full B3LYP optimization, analytic frequency/Hessian, and ESP workflow
from a standard Conda install runs on GPU. GPU4PySCF currently presents the more
complete open GPU candidate for SCF/DFT energies, gradients, Hessians, and
optimization. The intended policy is therefore a robust Conda CPU default
(`psi4`) plus an independently validated optional NVIDIA profile
(`gpu4pyscf`), selected by demonstrated workflow capabilities rather than by
the mere presence of a GPU.

The first complete installed-environment `181_ADIPATE_B3LYP` automatic RESP run
finished at 2026-08-30 18:32:43 Asia/Shanghai with `success=True` and
`production_ready=True`. User-observed elapsed time from the first invocation
was 7 h 43 min 8.785 s; effective elapsed time from the successful MPI-configured
restart was 7 h 36 min 59.076 s; QM wall time was 7 h 34 min 44.856 s. The five
ordinary CU-state jobs consumed 1 h 36 min 29.170 s, while the branch/crosslink
Opt/Freq alone consumed 5 h 51 min 25.036 s and its high-basis ESP another
6 min 49.886 s. This measured concentration of cost supports adaptive CPU and
GPU scheduling efforts focused on the branch/crosslink model.

### 2026-08-30 - Internalized package-local PolyConf chain-source generation

The first external-terminal `dry2d-build` attempt exited after 31.60 s before
any topology, cleanup, or annealing run. The direct blocker was the absence of
`package/uncrosslinked_chain_source/source.json`. This exposed an interface
regression: the validated rigid-chain packing path required a hidden manual
preparation artifact even though chain-source preparation had previously been
agreed to be part of `dry2d-build`.

The chain-source stage is now internalized. It reads the completed CU/state RESP
models, directional cap boundaries, active RTP atom order, and current residue
charge projection. Exact normalized-CU/state-role matches preferentially use a
portable registry of mature polymer geometries that were already validated in
the system181/271/361 work. Network graph isomorphism maps those geometries onto
the current CU atom identities and RTP names, so no historical absolute run
path, system-specific RTP atom name, or VP-specific residue label is used.
When no validated mature geometry is registered, the dedicated terminal or
normal ORCA-optimized RESP model provides an audited fallback geometry; the
typing-model grid coordinates remain forbidden as a physical chain source.

The current 181 adipate package generated a 150-CU PolyConf chain containing
2,552 atoms. All 150 residue atom inventories and orders match the generated
RTP, all 149 inter-CU CONECT bonds are present, and their lengths span
1.528359--1.530165 A. Rigid packing of ten copies produced a 25,520-atom,
1,500-residue dry box with a minimum interchain distance of 0.337577 nm and
direct z coordinates from 0.025 to 11.980 nm in the 12 nm box. The generated
chain PDB, chain audit, template audit, hashes, and settings are recorded under
`runs/181_adipate_b3lyp_v3/uncrosslinked_chain_source/`.

`dry2d-build` now materializes this contract automatically when it is absent or
invalid and proceeds only after the chain audit passes. PolyConf and NetworkX
are explicit installation dependencies, and the mature template registry is
included as package data. Focused tests pass 7/7 and the full suite passes
203/203. The failed original dry2d directory is retained as diagnostic evidence;
the formal rerun should use a new run directory to avoid stale proxy-selector
artifacts.

The installation doctor now treats PolyConf as a required Python dependency
for the `dry2d`, `gpu-dry2d`, and `full` profiles, so a new installation cannot
be reported ready for membrane construction while the chain builder is absent.
The chain-source contract provenance was also corrected: it now records the
actual template-level geometry sources rather than describing every template as
ORCA-derived. After these audit changes, focused tests pass 14/14 and the full
suite passes 204/204.

A concise standalone HTML development report was added as
`xpoly_development_report_20260830.html`. It separates audited capabilities,
the active 181 adipate dry-membrane rerun, and remaining scientific validation
risks so that runnable topology/geometry evidence is not overstated as final
force-field accuracy.

The first report draft was too high-level because it began with project status
and workflow summaries instead of explaining the user-facing chemistry model.
The report was restructured to place chemical input first. It now documents
ordered two-port CU semantics, zero-based branch indices, graph-inferred
three-port branch roles, two-port reacted linker semantics, actual terminal
caps versus RESP-only caps, per-CU charge targets, and the fact that
`--crosslinker-charge` targets the retained branch-A/linker/branch-B product
rather than the isolated linker. The accepted 181 adipate command is included
and annotated field by field, together with generated audit artifacts and the
current reaction-template scope boundary.

The chemistry-input section was further expanded to distinguish chemistry from
system size, document the larger CRU-neighborhood typing models versus compact
CU/state RESP models, and define the minimum audit gates required before an
input is considered ready for membrane construction. It also records that
`--cus-per-chain` counts CUs rather than CRUs and lists common port, index,
charge, cap-count, and SMILES failures.

At the user's request, the report now explicitly records the pyridine and
imidazole 181/271/361 series that were completed in earlier Codex sessions.
The example inputs are read from the historical normalized chemistry packages,
not reconstructed from memory. The report includes the full pyridine-181 and
imidazole-181 CLI chemistry inputs, the 271/361 CRU multiplicity and branch-index
changes, historical evidence directories, and imidazole accepted candidate
indices 02/01/04. It also distinguishes the historical hydroxy-terminated
polyether linker from the currently revalidated adipate-containing linker.

### 2026-08-31 - Generic dry2d multi-candidate recovery

The 181 adipate rerun in
`runs/181_adipate_b3lyp_v3_dry2d_retry_20260830/` completed the full physical
workflow rather than failing during construction. The package-local PolyConf
chain source, ten-chain packing, 360-requirement bonded-parameter coverage,
120-link selector, topology, 240 chloride counterions, cleanup, 11 ns formal
annealing, post-annealing ordinary EM, and geometry QC all completed. The final
post-EM structure has Fmax 440.33188 kJ mol-1 nm-1, no missing parameters, no
failed bonds or angles, no ring piercings, and no z-crossing bonds.

Candidate 0 was rejected only by the final spatial-distribution hard gate:
`xl_xy5_cv=0.4448782605` exceeded the retained limit of 0.40. All other hard
gates passed, including exact crosslink count, zero chain-endpoint CV,
chain-pair coverage 41, minimum partner degree 7, chain-pair maximum 5,
`xl_z10_cv=0.30046`, thickness CV 0.02086, and in-plane ratio 1.01621. The
uniformity limit was not relaxed; candidate 0 remains an auditable chemically
and geometrically clean but spatially rejected network.

This exposed an orchestration defect: generic `dry2d-build` accepted
`--min-successful-candidates` but ran only one candidate, whereas the older
fixed-system integration path already had a mature shared-first-dry
multi-candidate loop. That existing mechanism is now generalized rather than
duplicated. `dry2d-build` tries at most five deterministic network candidates
by default, reuses a checksum-audited accepted first-dry membrane for later
candidates, and stops early as soon as `--min-successful-candidates` is met.
`--candidate-count 1` retains the legacy single-candidate behavior. Candidate
set scores and the selected output are written at the top-level run directory.
Focused and full regression testing pass: 17/17 and 205/205 respectively.

The exact pre-relaxation structure produced by inserting ten rigid
PolyConf-built chains is
`runs/181_adipate_b3lyp_v3_dry2d_retry_20260830/package/uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.gro`.
Its paired visualization file is the PDB with the same stem. This stage contains
25,520 atoms in 1,500 residues, no chloride ions, and a
34.643224 x 34.643224 x 12.0 nm box. It must not be confused with
`first_dry_em.gro`, `first_dry_annealing_11ns.gro`, or
`first_dry_post_em.gro`, which are later relaxation products.

Candidate 00 has good crosslink-network topological uniformity even though it
failed the separate xy spatial-uniformity gate. All topology hard gates pass:
the 240 endpoints are distributed exactly evenly over ten chains
(`chain_endpoint_cv=0`, hence 24 endpoints per chain), 41 of the 45 possible
inter-chain pairs are represented (`coverage_fraction=0.9111`), every chain is
linked to at least seven distinct partner chains, and no chain pair carries
more than five crosslinks. `chain_pair_cv=0.4402` and `seq_bin_cv=0.1614` provide
additional non-gating diagnostics. The failed quantity is instead the spatial
5x5 xy-bin crosslink-center CV: 24 of 25 bins are occupied, but their counts
give `xl_xy5_cv=0.44488`, above the strict 0.40 limit. The polymer mass itself
is spatially uniform (`poly_xy5_cv=0.03193`, `inplane_ratio=1.01621`).

The possibility of continuing candidate 00 through another post-crosslink
annealing cycle was discussed. A further high-temperature cycle can produce
real xy rearrangement because the crosslink topology is fixed but chain and
crosslinker coordinates remain mobile under semi-isotropic pressure coupling.
However, the current `xl_xy5_cv` implementation uses one 5x5 grid fixed at the
box origin. A 41x41 scan of periodic grid-origin phases on the unchanged final
structure gave CV values from 0.2500 to 0.4751, a median of 0.3773, a mean of
0.3743, and 71.0% of phases at or below 0.40. Thus another annealing cycle could
make the single-origin metric pass merely by moving crosslink centers across bin
boundaries. The QC should first be made translation robust by reporting a
phase-averaged or phase-median CV and its spread; selecting the minimum phase
would be inappropriate. Only a structure that still fails this robust metric
should be sent to an additional annealing cycle followed by ordinary EM and all
final geometry gates.

An additional validation gap was identified: completion of the 11 ns schedule
does not demonstrate annealing convergence. The current formal schedule has two
thermal cycles (300->1500 K, high-temperature hold, and cooling), but its second
cooling ramp reaches 300 K only at 11 ns and ends immediately. Unlike the first
cycle, it has no final 300 K dynamics plateau; ordinary EM follows directly.
Consequently, the current `formal_annealing accepted=True` means only that the
scheduled dynamics and post-EM geometry gates completed. It must not be
reported as equilibrium or convergence evidence. The current MDP also has
`nstenergy=0`; retrospective thermodynamic analysis must use the 1 ps log
records, while structural analysis can use the 5 ps XTC frames.

The production workflow should add a distinct post-annealing 300 K
semi-isotropic equilibration stage and an adaptive convergence gate. It should
run in fixed-length chunks, evaluate blockwise potential energy, xy box area,
membrane thickness, polymer xy density, translation-robust crosslink xy
uniformity, and chain-orientation metrics, and require stationary behavior over
multiple consecutive blocks. A maximum duration must be retained so a
non-converged structure is reported rather than run indefinitely. Independent
annealing replicas remain necessary to assess reproducibility; stationarity of
one trajectory alone cannot establish global equilibration.

For the new final 300 K equilibration stage, C-rescale is selected as the sole
pressure-coupling method; a later Parrinello-Rahman stage is not required.
C-rescale provides the appropriate ensemble behavior missing from Berendsen
while retaining robust automated equilibration. The membrane setup remains
semi-isotropic: x and y scale together, z compressibility remains zero, and the
existing upper and lower walls are retained. V-rescale remains the temperature
coupling method. Convergence acceptance is determined from block statistics,
not merely from successful completion of a prescribed number of MD steps.

A literature-grounded draft convergence charter was added at
`docs/annealing_convergence_charter.md`. It separates annealing completion,
geometry acceptance, single-run stationarity, independent-replica
reproducibility, and production readiness. The proposed adaptive 300 K stage
uses 2 ns C-rescale blocks, starts testing after 6 ns, requires three
consecutive passes, and has a provisional 20 ns maximum. Its statistical gates
combine automated equilibration-time selection, statistical inefficiency,
effective sample size, block errors, temporal drift, polymer slow variables,
and translation-robust membrane metrics. The numerical durations, effective
sample thresholds, and structural tolerances are explicitly classified as
calibratable xpoly engineering defaults rather than universal physical laws.

The intended convergence question was subsequently clarified: the immediate
goal is to decide whether the number of repeated high-temperature annealing
cycles is sufficient, rather than whether a post-annealing 300 K trajectory is
stationary. These are now treated as distinct workflow states:
`annealing_cycle_saturated` and `stationary_single_run`. The current 11 ns
schedule cannot establish cycle saturation because cycle 1 has a 1 ns 300 K
terminal hold whereas cycle 2 ends immediately upon reaching 300 K. A focused
charter was therefore added at `docs/annealing_cycle_sufficiency_charter.md`.
It standardizes every cycle as heat/high-T hold/cool/300 K hold, requires at
least three comparable cycles and two consecutive passing cycle-to-cycle
comparisons, and evaluates membrane, chain-conformation, RDF, thermodynamic,
and geometry-integrity metrics. The default maximum is ten cycles, following
the adaptable PolyPal precedent that different polymers require different
numbers of cycles. For candidate00, the immediate method-development path is
to add a 1 ns 300 K hold after the existing second cycle, perform a diagnostic
cycle1/cycle2 comparison, and then run at least one complete standardized third
cycle before making any sufficiency claim.

The annealing-cycle objective was refined again. The user intends annealing to
search for the lowest accessible energy and wants membrane uniformity analyzed
only after the lowest-energy structure is selected. The cycle-sufficiency
charter was revised accordingly. Each annealing-cycle endpoint is now quenched
with an identical unconstrained ordinary GROMACS EM, and the resulting
potential energy is the sole optimization and stopping metric. Geometry and
topology checks remain validity gates so that a damaged structure cannot win
by reporting an artificial low energy; spatial-uniformity metrics do not enter
the stopping decision. The accepted scientific label is
`best_observed_minimum`, not a proven global minimum. The initial stopping rule
requires at least three cycles, an EM-repeatability-calibrated energy threshold,
two consecutive non-improving cycles, and a default maximum of ten cycles.
Under patience=2, the earliest formal stop is after cycle 4. Uniformity and
final 300 K behavior are evaluated only after selecting the best observed
minimum.

PolyPal was clarified as an external 2025 Python workflow for all-atom
amorphous-polymer simulation, not an xpoly dependency and not a crosslinking
engine. It connects QM calculations (for example ORCA), Q-Force force-field
generation, Assemble! chain construction, and GROMACS packing, equilibration,
annealing, and production simulation. Its relevance here is the published
adaptive annealing precedent: different polymers required different numbers of
cycles, so xpoly should test cycle sufficiency instead of fixing one universal
cycle count. PolyPal should not be confused with PolyParGen or polyply.

The PolyPal-inspired adaptive cycle policy was implemented as the independent
`xpoly-mainline annealing-energy-search` command. It reuses a completed dry2d
candidate without rebuilding or overwriting it, treats the existing final EM
as the completed-cycle baseline, and continues identical 6 ns cycles using
V-rescale, semi-isotropic C-rescale, the existing xy PBC/z-wall geometry, and
the 300->1500->1500->300->300 K schedule. Every cycle endpoint is quenched on a
copy with the standard unconstrained EM; only converged EM potential energies
are admitted. The command maintains `best_observed_minimum.gro`, applies a
per-atom energy tolerance and no-improvement patience, supports checkpoint
resume by rerunning the same CLI, and writes JSON/CSV audit records. Candidate00
plan validation found 32,360 atoms, baseline energy -449561.78 kJ/mol and Fmax
440.33188 kJ/mol/nm. Its cycle-3 C-rescale input passed a real GROMACS 2024.5
grompp probe with all 240 chloride ions and no missing parameters. The complete
test suite passes (208 tests).

Segment-level terminal progress reporting was also added to the restartable
annealing runner. Each checkpoint segment now prints its reached time, target
time, progress flag, and return code, while retaining the complete GROMACS
verbose output in the per-segment log files.

The adaptive cycle was changed to use phase-specific timesteps while retaining
the same 6 ns duration: 2 ns heating at 1 fs, 1 ns high-temperature hold at
2 fs, 2 ns cooling at 1 fs, and 1 ns 300 K hold at 2 fs. Because a GROMACS TPR
cannot change `dt` during one run, every cycle is now four checkpoint-connected
TPRs. Coordinates, velocities, thermostat state, and barostat state are passed
through the checkpoints. Hydrogen-bond constraints and fail-closed LINCS, NaN,
and abnormal-force checks remain active, since 2 fs at 1500 K is more
aggressive. Real GROMACS 2024.5 grompp probes passed for all four candidate00
phase MDPs with the existing checkpoint and topology.

The first external adaptive-annealing run exposed a phase-clock accounting
bug rather than a molecular-dynamics failure. GROMACS imported the state from
the existing 11000 ps checkpoint but reset the newly generated heating TPR's
clock to zero, as reported explicitly by grompp. The segmented runner
incorrectly added 11000 ps to the 2000 ps phase duration and therefore waited
for 13000 ps after the heating phase had already completed at 2000 ps. It then
repeated no-op checkpoint resumes until the no-progress guard stopped it. The
target is now the new phase TPR's own duration; the source-checkpoint time is
retained only as audit provenance. A regression test covers an 11000 ps input
checkpoint feeding a new 2000 ps phase. The full suite passes (209 tests), and
the real failed-run checkpoint was recovered to `phase_01_heat.gro` without
recomputing the completed 2 ns heating phase.

The next external resume exposed a distinct numerical-stability issue in the
1500 K hold. Full GPU offload failed reproducibly near step 600 with CUDA error
#700. A CPU replay of the identical 2 fs TPR passed that point but began LINCS
warnings near step 743 (1.486 ps) and then diverged rapidly, proving that the
CUDA error was a GPU manifestation of an unstable 1500 K/2 fs trajectory rather
than only a driver fault. In contrast, a 5000-step (5 ps) CPU probe from the
same coordinates, velocities, and coupling state completed cleanly at 1 fs
without LINCS warnings. The accepted schedule is therefore 2 ns heating at
1 fs, 1 ns 1500 K hold at 1 fs, 2 ns cooling at 1 fs, and only the final 1 ns
300 K hold at 2 fs. Failed-run audit migration permits this timestep reduction
without discarding the cycle-2 energy baseline or the completed cycle-3 heating
checkpoint, while still rejecting changes to source structures, topology,
cycle criteria, or GROMACS executable identity. The full suite passes (211
tests), and the actual run directory has been migrated to the new schedule.

An additional resume failure was traced to audit identity rather than MD. A
non-executing preflight had recorded the base Conda prefix, whereas the user's
real command correctly ran inside `xpoly-gpu`; strict whole-dictionary equality
mistook this volatile discovery metadata for a scientific configuration
change. Configuration comparison now ignores the active environment prefix and
executable-search trace while continuing to require the same resolved GROMACS
executable, source/checkpoint/topology hashes, annealing schedule, pressure,
temperature, cycle criteria, and energy threshold. The candidate00 audit was
preflighted under the same `xpoly-gpu` metadata as the external terminal and is
ready to execute. The complete suite passes (212 tests).

The candidate00 adaptive annealing energy search completed successfully in
2:10:55 wall time and stopped as `saturated` after cycle 6. Valid quenched
endpoint energies for cycles 2 through 6 were -449561.78, -447572.69,
-450054.25, -449860.56, and -442921.69 kJ/mol. Cycle 4 improved the previous
best by 492.47 kJ/mol, exceeding the 32.36 kJ/mol system-size tolerance; cycles
5 and 6 then produced two consecutive non-improvements and satisfied the
patience criterion. The selected `best_observed_minimum.gro` is byte-identical
to cycle 4 `quench_em.gro` and has Fmax 442.87259 kJ/mol/nm. All cycle endpoint
EM calculations were valid. The result is an accepted best-observed minimum,
not a mathematical proof of the global minimum.

The dry-membrane uniformity hard gates were then recomputed specifically for
the selected cycle-4 `best_observed_minimum.gro`, rather than reusing the old
formal candidate metrics. Eight of nine gates pass: 120 crosslinkers,
chain_endpoint_cv 0, chain-pair coverage 41, minimum partner degree 7,
chain-pair maximum 5, xl_xy5_cv 0.33333, xl_z10_cv 0.17078, and thickness_cv
0.03108 all satisfy their limits. The sole failure is inplane_ratio 1.04471
against the <=1.04 gate. Thus annealing repaired the old xl_xy5_cv failure
(previously 0.44488) but the best-energy structure is still narrowly outside
the formal in-plane isotropy limit. It must not yet be labeled uniformity-gate
accepted.

For the selected cycle-4 final 300 K hold, the pressure-coupling configuration
was checked directly from `phase_04_300k_hold.mdp`: C-rescale,
semi-isotropic coupling, `ref_p = 100 0`, and `compressibility = 4.5e-5 0`.
Therefore the controlled thermodynamic quantity is the lateral membrane
pressure `(Pxx + Pyy) / 2`, targeted at 100 bar; the z box dimension is fixed
and `Pzz` is not barostatted. Across the complete 1 ns hold (including both EDR
parts), the step-weighted means were Pxx = 140.94 bar, Pyy = 54.05 bar, and
lateral pressure = 97.50 bar. The ordinary scalar GROMACS pressure was -23.30
bar because it includes Pzz = -264.89 bar from the fixed-z wall/slab geometry;
it is not the appropriate convergence observable for this 2D semi-isotropic
protocol. The subsequently selected quenched EM structure has no equilibrium
"current pressure" by itself.

The user and developer also reviewed the practical meaning of the selected
structure's inplane_ratio = 1.04471. The implementation reports the ratio of
the two principal variances, so this is 4.47% at the variance level but only
`sqrt(1.04471)-1 = 2.21%` at the physically intuitive principal RMS-extent
level. It exceeds the deliberately strict 1.04 hard gate by just 0.00471
(about 0.47% relative to the gate). It is therefore a reasonably good physical
result for a finite dry crosslinked membrane, although the audit must continue
to report the hard gate as failed unless the threshold is formally revised.
Scientific interpretation and deterministic benchmark acceptance should
remain separate.

No universal literature rejection threshold was identified for this exact
custom 2D principal-variance ratio. A practical xpoly policy for membranes
intended to be in-plane isotropic is: preferred/pass at <=1.05; conditional
review from 1.05 to 1.10 using density, thickness, crosslink-distribution and
replicate evidence; normally reject or re-anneal above 1.10; and regard values
above 1.20 as clearly anisotropic unless anisotropy is an intended material
feature. The 1.10 and 1.20 ratios correspond to principal RMS-extent
differences of about 4.88% and 9.54%, respectively. This is a proposed xpoly
engineering policy, not a published universal physical constant.

The user selected `inplane_ratio <= 1.05` as the actual hard acceptance line,
superseding the earlier 1.04 policy and the tentative wider review bands. The
mainline now defines this once as `INPLANE_RATIO_MAX = 1.05`; both candidate
acceptance and the emitted hard-gate audit consume that constant. The boundary
is inclusive: 1.05 passes and any value above 1.05 fails. A regression test
covers both sides of the boundary, and the complete suite passes (213 tests).
The previous candidate00 1.04 audit remains unchanged as historical evidence;
a separate 1.05-policy reevaluation accepts the cycle-4 structure with no
failed uniformity gates.

The adaptive repeated-annealing implementation is also retained in the
20260828 mainline. It is exposed as the standalone
`annealing-energy-search` command, implemented in
`xpoly_mainline/annealing_energy_search.py` and registered in `cli.py`. Each
additional cycle runs heat, high-temperature hold, cool, and 300 K hold phases,
then performs an ordinary EM quench so cycle energies are comparable. The
default significance threshold is 0.001 kJ mol^-1 per atom, with at least three
cycles, at most ten cycles, and a patience of two consecutive cycles without a
significant new minimum. The lowest valid quenched structure is retained even
when it is not the last cycle. Configuration identity, checkpoints, segmented
GROMACS execution, safe timestep fallback, and resume behavior are audited and
covered by tests. For candidate00 this stopped as energy-search `saturated` at
cycle 6 and selected cycle 4. This establishes a practical annealing-energy
saturation criterion, not proof of thermodynamic equilibrium. At present the
command remains a separate post-dry2d stage; `dry2d-build` does not yet invoke
it automatically.

An end-to-end defect review was made after the external 181-adipate test. The
reproducible implementation failures exposed by that run have been retained as
general mainline fixes rather than local run-directory workarounds: resumable
and checksum-verified GROMACS source download; host-CUDA discovery and build;
one-command managed GROMACS plus LAMMPS-sidecar installation including
`libcudart`; fail-closed ORCA MPI prerequisite reporting; typing -> bonded
coverage -> RESP stage ordering; native GROMACS wildcard-class extension;
package-local PolyConf chain-source generation with exact RTP atom inventory
and order; automatic dry2d bonded-coverage recheck; generalized counterion
placement and dry2d orchestration; checkpoint phase-clock handling; safe
1500 K timestep fallback; and scientific-configuration-aware resume matching.
The complete regression suite passes (213 tests), and the real package audits
accept installation, typing, all 360 bonded requirements, RESP, geometry,
topology, connectivity, adaptive annealing saturation, and the new 1.05
uniformity reevaluation.

Two integration qualifications remain explicit. First, adaptive repeated
annealing is a separate command and is not yet automatically invoked by
`dry2d-build`. Second, the original `dry2d_completion_audit.json` remains false
because it is immutable evidence generated under the old 1.04 gate; the new
1.05-policy reevaluation is accepted in a separate audit. External ORCA and its
ABI-compatible MPI runtime also remain documented prerequisites, not bundled
xpoly dependencies. Therefore the individual defects are fixed, but the
single-command chemistry-to-energy-saturated-final-membrane orchestration is
not yet complete.

The adaptive annealing stage has now been integrated into `dry2d-build` behind
the explicit `--anneal-until-energy-saturated` option, which requires
`--execute-formal-annealing`. The dry2d candidate path passes configurable
minimum/maximum cycles, patience, per-atom energy tolerance, pressure,
temperature, thread count, and segment duration into the existing checkpointed
energy-search implementation. After saturation, xpoly reruns bond, angle,
piercing, membrane-geometry, and dry-uniformity QC on the historical
`best_observed_minimum.gro`. Final hard-gate selection and
`make_membrane_crosslinked` packaging now consume that structure and its
topology rather than the last cycle or fixed 11 ns endpoint. The completion
audit contains the energy-search audit, best-observed post-QC, and effective
final post-annealing QC as separate records. Omitting the new option preserves
the previous formal-only behavior.

An isolated real-data probe reused the completed candidate00 cycle-2--6 search
without rerunning MD. It selected cycle 4 at -450054.25 kJ/mol, reran all final
QC, recovered inplane_ratio 1.0447134159, passed the 1.05 hard gate, and created
the selected membrane package from the wrapped best-observed structure. This
probe exposed and fixed one additional resume issue: discovery of the identical
GROMACS executable via `XPOLY_GMX` versus an explicit internal path is runtime
metadata, not a scientific configuration change. Resume identity now compares
the resolved executable path while ignoring its discovery origin. Targeted
tests and the real-data probe pass. Python compilation checks succeed and the
complete regression suite now passes 217 tests.

The current mainline is ready to start a completely new run of the accepted
181-adipate chemistry without modifying the v3 package or its historical dry2d
candidate. A new chemistry-package directory must be used for
`copolymer-input --auto-resp`, which now includes force-field package generation, and
a separate new dry2d run directory must be supplied to `dry2d-build`. The new
dry2d invocation can opt into the integrated energy-saturation stage with both
`--execute-formal-annealing` and `--anneal-until-energy-saturated`. ORCA and its
ABI-compatible OpenMPI module remain external prerequisites for the RESP
stage; managed GROMACS and the managed LAMMPS sidecar are resolved internally
after activating `xpoly-gpu`.

For the new independent run, the recalled accepted chemistry is the revised
non-hydroxylated 181-adipate input: one zwitterionic sulfonate-substituted
pyridinium CU, eight neutral pyridine CUs, and one styrene CU per ten-CU CRU;
branchable zero-based CU indices 1 through 8; pyridinium-N branch product;
and the symmetric two-port linker
`[*:1]CCOCCOCCOC(=O)CCCC(=O)OCCOCCOCC[*:2]`. All CU targets are neutral,
the retained branch-A/linker/branch-B product charge is +2, physical terminal
caps are H, and every CU uses the methyl RESP cap `[C[*]]`. This is distinct
from the older epoxide-opening/hydroxylated linker input.

The chemistry definition and membrane scale now enter through the same
`copolymer-input` command while remaining separate fields in the audit model.
The command accepts `--chains`, `--cus-per-chain`, and `--crosslinks` as an
all-or-none group, validates their compatibility with the CRU and eligible
branch sites, and writes an immutable `target_system.json`. For the 181-adipate
case these are 10 chains, 150 individual CUs per chain, and 120 crosslinkers;
the ten-CU CRU is therefore repeated 15 times per chain. Each +2 crosslinked
product implies 240 chloride counterions, which xpoly derives from the stored
target contract.

The `copolymer-input --auto-resp` orchestration has also been extended. Its
fail-closed order is now chemical input, Foyer atom typing, bonded-parameter
coverage, ORCA RESP, and automatic `copolymer-cu-state-gromacs-package`
generation. A force-field packaging failure makes the overall command fail.
The standalone RESP and force-field-package commands remain available for
recovery and diagnostics; a successful standalone CU-state RESP command also
packages the force field automatically. `dry2d-build` can inherit all three
scale values from the chemistry package, and refuses explicit values that
conflict with the stored target. A real PE CLI scale probe passed, and the
complete regression suite passes 221 tests.

The main command was subsequently extended with `--auto-dry2d` so users can
request the membrane build in the same invocation. This option implies
`--auto-resp` and requires the three stored scale arguments. It starts dry2d
only after Foyer typing, bonded coverage, RESP, and GROMACS force-field
packaging have all passed. The default dry2d route executes topology,
structural cleanup, formal annealing, and adaptive energy-saturation annealing;
it attempts up to five deterministic network candidates and stops after one
successful candidate. The dry2d directory defaults to `<out-dir>_dry2d`, while
`--dry2d-run-dir` allows an explicit location. Exceptions and ordinary
rejections are both written fail-closed to
`copolymer_end_to_end_pipeline_audit.json` rather than leaving a misleading
running state.

## 2026-09-03: validated candidate00 structure/topology/force-field bundle

The accepted multi-cycle annealing result for `181_ADIPATE_B3LYP` candidate00
is `annealing_energy_search/best_observed_minimum.gro`. Its SHA-256 checksum is
identical to `cycle_04/quench_em.gro`, confirming that cycle 4, rather than the
last executed cycle, supplied the selected minimum. The compatible topology is
`annealing_energy_search/cycle_04/topol.top`; the topology copies used in
cycles 3--6 and `package/formal_annealing/topol.top` are byte-identical. The
topology includes the generated force field at
`package/generated_forcefield/10Q5_181_ADIPATE_B3LYP.ff` and contains one
crosslinked polymer network molecule plus 240 chloride ions. These three items
must be retained together when the accepted membrane is archived or reused.

## 2026-09-03: GPU4PySCF automatic fallback mainline

To preserve the stable 20260828 baseline, the new implementation was placed in
`xpoly_mainline_20260902`. The one-command chemistry-to-dry2d route now defaults
to `xTB -> GPU4PySCF -> constrained RESP`, with PySCF CPU as an automatic,
audited fallback. ORCA remains an explicit reproduction backend. The existing
CU/state RESP equivalence groups, retained-fragment net-charge constraints,
minimum-L2 projection, and three-decimal charge-preserving rounding were not
replaced.

The new `xpoly-qm` sidecar isolates PySCF/GPU4PySCF/CuPy constraints from the
Foyer/GROMACS main environment. xpoly performs a calibrated AO-count/VRAM
preflight, writes geometry and density checkpoints, and records every GPU and
CPU attempt in `cu_state_qm_execution_audit.json`. A charged GFN2-xTB
preoptimization receives the model charge and unpaired-electron count
explicitly.

The production worker was validated on GPU and CPU. For a real 21-atom CU,
the ORCA-compatible 0.30 A / 2.80 A CHELPG grid produced constrained RESP
charges with RMSE 0.001449 e and maximum absolute difference 0.003444 e versus
the prior ORCA route. Unit and workflow regression tests cover VRAM rejection,
GPU runtime failure, geometry-checkpoint CPU continuation, charge-aware xTB
execution, and atom-order-preserving charge projection.

Follow-up validation confirmed that xTB can preoptimize charged RESP models
when xpoly passes the model net charge with `--chrg` and the unpaired-electron
count with `--uhf`. This does not make charge and spin interchangeable, and it
does not replace the B3LYP stationary-point/frequency gate or the final ESP and
constrained RESP stages. The PySCF worker therefore now selects RKS for closed
shells and UKS for open shells, accepts either one- or two-spin density
checkpoints, and sums alpha/beta densities when evaluating the ESP.

The installation doctor gained an `auto-dry2d` profile. It requires the
managed xTB executable and a working PySCF CPU fallback; GPU4PySCF availability
is recorded as a capability rather than a hard installation gate because the
documented automatic CPU fallback is intentional. QM sidecar discovery checks
the actual runtime Python prefix as well as `CONDA_PREFIX`, preventing a stale
outer-shell environment variable from hiding the managed sidecar.

## 2026-09-03: user control over fitting execution

RESP execution is opt-in at the chemistry-input boundary. `copolymer-input`
without `--auto-resp` only prepares and audits the chemical-input package;
`--auto-resp` runs typing, bonded coverage, QM Opt/Freq/ESP, constrained RESP,
and force-field packaging. `--auto-dry2d` implies `--auto-resp`. At the recovery
command level, `copolymer-cu-state-resp --execute` starts calculations, while
omitting `--execute` only collects/audits existing outputs.

This switch concerns charge fitting. The existing specialized QM bonded-term
and torsion-fitting modules are not yet exposed as one general automatic
`copolymer-input` option. The mainline currently applies a fail-closed bonded
coverage gate before RESP and stops on unresolved parameters instead of
silently launching or guessing a bonded-parameter fit.

Clarification: the requested user choice is not whether to fit RESP charges;
RESP fitting remains required. It is whether xpoly should automatically launch
QM parameterization when the bonded-coverage gate finds genuinely missing
force-field terms. The proposed public interface is an explicit
`--missing-parameter-policy fail|fit`, defaulting to `fail`. `fit` should first
inventory the unresolved bond/angle/proper/improper classes, invoke only the
appropriate validated fitting workflow, record parameter provenance and fit
quality, rerun the same coverage gate, and continue to RESP only when coverage
becomes complete. Failed or unsupported fitting must remain a hard, audited
blocker and must never be replaced by guessed parameters.

A third explicit policy is required for pragmatic model construction:
`--missing-parameter-policy ligpargen-provisional`. Under this policy xpoly may
run the LigParGen CLI on an audited local model and import only bonded terms
that remain unresolved after native GROMACS parameters and documented analogue
transfers. LigParGen charges must be discarded in favor of xpoly's required
constrained RESP charges; its output must not overwrite Foyer atom typing,
native GROMACS rows, or already accepted parameters. Imported bond, angle,
proper/improper, and 1-4 information must be graph-mapped, unit/function-form
checked, conflict-checked, and recorded as
`ligpargen_provisional_parameter`. The resulting model may proceed for
structure construction and validation because the user explicitly selected
this policy, but audits and reports must retain a prominent provisional-force-
field caveat rather than describing it as QM validated.

## 2026-09-03: implemented LigParGen provisional bonded-parameter mode

The mode is now implemented as
`--missing-parameter-policy ligpargen-provisional`; the unchanged default is
`fail`. It runs only when the common pre-RESP coverage gate reports unresolved
bond, angle, or proper terms. Each requirement is represented by a graph-
extracted, hydrogen-capped local model rather than a full CRU-neighborhood
oligomer. Aromatic rings are kept intact, the local formal charge is passed
explicitly to LigParGen/BOSS, and cut multiple bonds are rejected.

The importer verifies LigParGen's OPLS defaults, GROMACS function forms, graph
mapping, and the proper-torsion 1-4 pair. It conflict-checks parameter
signatures before writing an accepted layer. Foyer types, LigParGen atom types,
and LigParGen CM1A charges are not imported; xpoly constrained RESP remains
authoritative. The same accepted exact class rows are consumed by the coverage
resolver and appended to the generated `ffbonded.itp`, preventing a gate versus
runtime mismatch. Every row is classified as
`ligpargen_provisional_parameter / boss_oplsaa_local_fragment`, and the package
retains a non-production caveat.

A real BOSS smoke test used a 512-atom pyridinium CRU-neighborhood graph. xpoly
reduced the `XPYN-CT-CT-CT` target to a 27-atom, charge +1 local model and
successfully recovered and graph-mapped the RB term with its corresponding
1-4 pair. The full test suite passed with the default fail-closed behavior
unchanged.

### Improper scope clarification

For the currently targeted polymers, missing improper parameters are expected
to be uncommon. Foyer typing plus xpoly's molecular-graph analysis identifies
the planar aromatic/carbonyl centers and generates the required improper
quartets before the bonded-coverage gate. Those assignments normally resolve
to existing GROMACS improper macros and parameters. Therefore the provisional
LigParGen mode focuses on missing bond, angle, and proper terms. Identification
of an improper quartet and availability of its force-field parameter remain
separate checks: if a genuinely unsupported improper is encountered, xpoly
reports it as a hard blocker rather than silently guessing a parameter.

### Nonbonded isolation guarantee

The LigParGen provisional layer writes only exact `[ bondtypes ]`,
`[ angletypes ]`, and function-3 `[ dihedraltypes ]` rows into the copied
`ffbonded.itp`. It does not modify `ffnonbonded.itp`, `atomtypes.atp`, Foyer
atom-type assignments, Lennard-Jones parameters, or xpoly RESP charges.
LigParGen 1-4 pairs are used only to verify that a recovered proper torsion has
the expected topological 1-4 relationship. Pair generation and scaling remain
under the original OPLS `gen-pairs=yes`, `fudgeLJ=0.5`, and `fudgeQQ=0.5`
defaults.

### Parameter-target identity and current context granularity

The provisional workflow identifies a missing interaction at two levels. The
coverage audit supplies the exact typing model and source atom-name path used
to extract the LigParGen local model. After graph-isomorphic mapping identifies
the corresponding LigParGen term, xpoly installs its numeric parameters under
the original xpoly/GROMACS bonded-class tuple, never under LigParGen's atom
types. The common coverage gate is then rerun against that same tuple.

Coverage defines a unique requirement by interaction kind, Foyer atom types,
xpoly bonded classes, and resolution status. The adaptive LigParGen mode samples
up to three distinct full-model occurrences of each requirement. Each sampled
context must supply at least two distinct overlap-size fragments, unless one
fragment already covers the complete source graph. The exact bonded-class row
is accepted only when every retained fragment and context gives an identical
function and parameter signature.

### PolyParGen fragment-overlap precedent

The original PolyParGen paper (Yabe et al., 2019,
https://doi.org/10.2477/jccjie.2018-0034) divides a large polymer into
overlapping partial structures small enough for LigParGen (approximately 150
atoms), adds hydrogens at cut bonds, and avoids cutting double bonds, triple
bonds, and rings because their parameters depend on preserved chemical
structure. Parameters from overlapping partial structures are mapped and
combined after duplicate overlap atoms and artificial terminal hydrogens are
removed.

PolyParGen v2 (Yabe et al., 2020,
https://doi.org/10.2477/jccjie.2019-0031) generalizes the split procedure to
crosslinked and condensed-ring graphs. It adds five overlap atoms around a
split part, caps boundaries according to bond order, reduces the core split
size if the resulting fragment exceeds 150 atoms, removes fragments completely
contained in another fragment, and offers a ring-preservation setting. It uses
CML input so that bond orders remain explicit. A failed parameter-generator
run can be retried after additional structure optimization.

The published wording is "five overlap atoms", not an unambiguous five-bond
graph radius. Therefore xpoly should not equate this mechanically with
`radius=5`. The transferable design is an overlap/shielding invariant: target
interactions must lie inside a chemically complete retained region, cut sites
must avoid rings, multiple bonds, conjugated/resonant groups, and charged
functional groups, and fragments must remain within the LigParGen size limit.
The historical paper used an approximately 150-atom tool limit. The current
xpoly LigParGen CLI policy uses the user-confirmed 200-atom limit, allowing a
larger overlap buffer while retaining a hard audited bound. This supports
replacing the fixed-radius-only criterion with adaptive chemical-group
completion plus multi-size stability checks.

### Relationship between Foyer and LigParGen molecular models

The Foyer and LigParGen inputs are not the same physical model file. Foyer
receives the full CRU-neighborhood typing model so that terminal, ordinary,
branch, crosslinker, and neighboring-CU chemical environments can influence
atom typing. If that typed graph exposes a missing bonded interaction, the
LigParGen fallback extracts only the target atom path and its local graph
neighborhood, completes any intersected aromatic ring, and hydrogen-caps cut
single bonds.

Both models are derived from the same xpoly molecular graph and preserve the
same source atom names. Consequently the local LigParGen term can be mapped
back to the exact Foyer-typed atom path and then installed under xpoly's
GROMACS bonded classes. This shared graph identity provides traceability, while
the smaller LigParGen model avoids sending a very large CRU-neighborhood or
crosslinked oligomer to BOSS. The H-capped local approximation is one reason
the resulting parameter remains classified as provisional.

Following the PolyParGen review, this implementation was replaced by an
adaptive overlap-consensus gate. It completes intersecting rings,
conjugated/resonant regions, charged groups, and a sensitive-group coordination
shell, then searches increasing radii until every sampled context has at least
two distinct atom sets (or one model covers the complete source graph).
Duplicate radius results are not treated as independent evidence. All retained
models must produce an identical LigParGen function and parameter signature.
The hard size limit is 200 atoms.

In the real pyridinium smoke test, chemical completion made radii 2, 3, and 4
produce the same atom set, so radii 3 and 4 were correctly discarded as
duplicates. Radius 2 gave a 33-atom model and radius 5 a distinct 36-atom model.
Both returned the identical `XPYN-CT-CT-CT` RB coefficients, allowing the
consensus gate to accept the provisional row.

### Real 181 coverage-to-package test on 2026-09-03

A controlled end-to-end test used the retained 181 adipate Foyer typing graphs.
The native `C_2-CT-CT-CT` proper row was removed only from a temporary copy of
the reference force field. The first coverage run then failed as intended with
two directional requirements and no unrelated missing terms.

The provisional workflow sampled three real branch contexts for both
directions. In every context, radius 2 produced a 20-atom capped fragment and
radius 3 produced a distinct 26-atom fragment. All 12 LigParGen/BOSS evaluations
returned the same function-3 RB coefficients:

`-4.960, 6.286, 1.310, -2.636, 0.000, 0.000 kJ mol^-1`

The two directional requirements collapsed to one canonical explicit bonded
row. The repeated coverage gate resolved all 360 unique requirements with zero
missing terms, and the generated GROMACS package installed exactly one
`ligpargen_provisional_parameter` row. The production caveat remains explicit;
LigParGen atom types, CM1A charges, and nonbonded parameters were not imported.
The complete Python regression suite passed (`234 passed`). Temporary test
artifacts are under `/tmp/xpoly_ligpargen_e2e_20260903`.

### Limits of local-fragment chemical-environment recovery

The current graph mapping guarantees target identity: the recovered LigParGen
term corresponds to the same source atom path reported as missing by xpoly.
It does not prove that even chemically completed, overlap-stable fragments
retain every relevant influence of the full polymer environment. Substitution,
long-range electrostatics, and steric control of a torsion can extend beyond
the largest accepted local model. Moreover, a stable local LigParGen assignment
is still an analogue parameter rather than proof of junction-specific QM
accuracy. Failure to reach overlap/context invariance therefore remains a hard
blocker and should request a larger model or QM fitting.

### LigParGen target-class compatibility finding

The controlled `C_2-CT-CT-CT` test exposed a distinction between graph identity
and force-field-type identity. The xpoly source graph around the target was
chemically correct: `ester C(=O)-CH2-CH2-CH2`, with the ester single-bond O and
carbonyl double-bond O both present. The capped radius-2 model was chemically a
monomethyl hydrogen adipate fragment; the ester containing the target torsion
was retained intact, while only the remote ester terminus was converted to a
carboxylic-acid cap.

Foyer/GROMACS assigned the target carbonyl `opls_465`, whose GROMACS bonded
class is `C_2` and whose force-field description explicitly identifies an ester
carbonyl. LigParGen/BOSS instead returned the numerical torsion associated with
`C-CT-CT-CT`; those coefficients match the GROMACS/BOSS butanamide-labelled row
rather than the native GROMACS `C_2-CT-CT-CT` row. Therefore overlap/context
consensus proves only that LigParGen repeats the assignment consistently. It
does not prove that the LigParGen target class is chemically equivalent to the
Foyer/GROMACS target class.

A production acceptance gate must consequently check both identities:

1. the mapped atom path, connectivity, bond orders, formal charges, and local
   functional-group fingerprint are preserved; and
2. every LigParGen target atom's bonded class is mapped to an explicitly
   accepted Foyer/GROMACS class equivalence.

An unmapped mismatch such as LigParGen `C` versus Foyer/GROMACS `C_2` must block
automatic installation even when all overlap fragments agree. It may proceed
only as an explicitly reviewed analogue transfer or after QM validation.

### Atom-typing authority remains an open design decision

During development, Foyer must not yet be declared the sole atom-typing
authority. Earlier xpoly work found at least one chemical environment for which
the available Foyer SMARTS definition was insufficiently specific and the
corresponding GROMACS OPLS-AA atom-type descriptions and bonded-class metadata
were needed to complete the assignment correctly. The present ester case
shows the complementary situation: Foyer's `opls_465` assignment and the
GROMACS ester description agree and are more specific than the LigParGen/BOSS
classification.

The development-stage resolver should therefore use independent evidence:

1. Foyer SMARTS/type assignment;
2. exact GROMACS OPLS-AA atom-type descriptions, bonded classes, and parameter
   coverage;
3. LigParGen/BOSS classification as lower-priority diagnostic or fallback
   evidence; and
4. QM or curated literature evidence when the preceding sources conflict.

Every agreement, augmentation, and conflict should be audited. Before a
released xpoly version claims one authoritative atom-typing source, these
rules should be consolidated into a versioned xpoly atom-typing registry with
explicit provenance and regression tests, rather than equating authority with
Foyer alone.

### Charged local structures require dedicated hard gates

The pyridinium and imidazolium regressions show that a charged local structure
cannot be treated as an ordinary neutral fragment with only a different total
charge. In the 181 family, a pre-existing pyridinium/sulfonate CU is
zwitterionic, while reaction of two neutral pyridine branch sites forms two
new N-alkylpyridinium centers and makes the crosslinked product charge `+2`.
The chloride counterions neutralize the final membrane but must not be included
in the covalent branch/crosslinker RESP or atom-typing model.

Every charged-state model must satisfy the following gates:

1. preserve explicit formal charges, bond orders, aromaticity, valence, the
   complete charge-delocalized ring or resonance group, and its first chemically
   distinguishing substituent shell;
2. forbid fragment cuts through charged, aromatic, conjugated, resonant, or
   multibond functional groups; if chemical completion exceeds the 200-atom
   LigParGen limit, block rather than truncate;
3. verify the integer model charge against the declared CU/state or crosslinked
   product charge before any external parameter tool is run;
4. combine Foyer SMARTS evidence, GROMACS OPLS-AA type/class metadata, and the
   applicable curated CL&P ionic layer, retaining separate provenance for every
   assignment and rejecting unresolved conflicts;
5. use xpoly's constrained RESP result as the final charge source; never import
   LigParGen CM1A charges merely because its bonded term is considered;
6. audit every charged-junction bond, angle, proper, improper, and 1-4 path
   separately from parameters internal to the established ionic moiety; and
7. require overlap/context invariance plus atom-type/class compatibility before
   accepting any LigParGen provisional bonded term.

Pyridinium and imidazolium must remain distinct chemical states and parameter
families. A parameter validated or fitted for one N-onium family cannot be
renamed into the other solely because both atoms carry positive formal charge.

### Implemented charged-junction LigParGen class gate on 2026-09-03

The LigParGen provisional implementation now checks the bonded class assigned
to every atom of the exact target interaction. Automatic acceptance requires
an exact positional match between the xpoly/GROMACS target classes and the
LigParGen/BOSS classes. Numerical agreement across larger overlap fragments is
still required, but it is no longer sufficient by itself. A mismatch is
retained in `rejected_candidate_rows` with per-atom class evidence and causes
`accepted=false`, `applied_row_count=0`; no bonded row is installed.

This gate was tested on the real reacted 181 branch junction
`CA-XPYN-CT-CT`. Radius-2 and radius-3 local fragments contained 25 and 28
atoms, respectively, both retained formal charge `+1`, and both completed
LigParGen successfully. LigParGen nevertheless classified the target as
`CM-NS-CT-CT`, while xpoly/CL&P classified it as `CA-XPYN-CT-CT`. BOSS's own
`cout` showed that it had selected torsion Type 329, described in
`oplsaa.par` as `C-C-N-CT` for dicarbonyls. Its resulting RB coefficients
`0.628, -2.092, 1.464, 0, 0, 0` also differ from the direct CL&P III
`CA-XPYN-CT-CT` coefficients `1.092, 0, 2.080, 0, -3.172, 0`.

The corrected workflow therefore rejected both LigParGen candidates rather
than treating their overlap invariance as chemical validation. In a separate
run using the unmodified force-field sources, the same charged 181 typing graph
passed all `360/360` unique bonded requirements. Its ionic terms were resolved
through direct CL&P III parameters, documented CL&P analogue transfers, native
GROMACS parameters, and native OPLS pair generation. The practical policy is:

1. established CL&P/GROMACS ionic parameters remain higher-priority sources;
2. LigParGen may carry and process an integer-charged local model, but its
   charges and nonbonded types remain discarded;
3. LigParGen cannot silently replace an ionic bonded class with a generic BOSS
   analogue; and
4. a non-exact class relationship requires a separately curated equivalence or
   QM validation before it can become an accepted parameter source.

The complete regression suite passed after this change (`236 passed`). The
real charged diagnostic audit is stored under
`runs/ligpargen_charged_branch_pyridinium_20260903/ligpargen_provisional/`.

## 2026-09-04: Reproducible environment split and PolyConf source correction

The `20260902` installation keeps GPU4PySCF out of the main `xpoly-gpu`
dependency set. A complete installation nevertheless changes the main
environment by installing xpoly `0.3.0.dev0` and adding the managed QM wrapper
and activation metadata. GPU4PySCF, PySCF, CuPy, and xTB are installed in the
separate `xpoly-qm` sidecar; LAMMPS/OpenMPI remain in `xpoly-lammps`.

An external clean-environment test exposed that `polyconf==1.0` cannot be
resolved from PyPI. The packages published there as `polyconf` 0.1/0.2 are an
unrelated configuration library and do not provide the required
`polyconf.Monomer`, `polyconf.PDB`, or `polyconf.Polymer` APIs. xpoly actually
uses the PolyConf subproject in OMaraLab PolyConstruct.

All main-environment definitions and `pyproject.toml` now pin that subproject
to validated PolyConstruct commit
`55f0f83f715c0828eac9c5c60c6cf28d1beb47fd` using its GitHub source archive.
PolyConf runtime dependencies such as MDAnalysis are supplied by Conda before
pip installs the subproject, preventing pip from replacing the main NumPy or
RDKit stack. The pinned archive was downloaded independently and produced a
valid `polyconf-1.0` wheel; xpoly's own wheel metadata also retained the direct
source requirement correctly. The regression suite then passed (`237 passed`).

## 2026-09-04: ordinary-polymer mode without crosslink chemistry

The three reaction inputs (`--branching-residue`, `--branching-index`, and
`--crosslinker`) are now an all-or-none group. When all are omitted, xpoly
generates only START/NORMAL/END CU-state typing and RESP models, writes the RTP
and GROMACS force-field package with zero special-bond rules, and skips branch,
XLINK, crosslink-charge, counterion, selector, and cleanup concepts.

Ordinary mode rejects a nonzero crosslink count. Supplying
`--cus-per-chain N` together with `--auto-resp` additionally materializes one
audited PolyConf chain after the RESP and force-field gates pass; omitting the
chain length stops at the force-field package. `--auto-dry2d` remains reserved
for crosslinked membranes. Alkane-like residues with no graph-derived
planarity improper are now correctly accepted as requiring zero impropers,
while any unresolved improper remains a hard failure.

An end-to-end PE package smoke test then exposed a historical system-181
assumption in the RTP continuation-bond writer: it recognized a CRU boundary
only as `CU9 -> CU0`. This was replaced by graph-edge direction determined
from the actual `(CRU copy index, CU slot)` ordering. A one-CU CRU now writes
the `START -> NORMAL` and `NORMAL -> END` continuation bonds correctly, while
arbitrary multi-CU CRUs no longer depend on a fixed ten-CU layout. The PE
GROMACS force-field package completed with zero missing atom types, and the
full regression suite passed after the correction (`246 passed`).

### Ordinary dry-film execution boundary

The absence of all three reaction fields now controls the downstream dry-film
workflow as well as chemistry generation. An ordinary polymer may request one
or more chains, but its crosslink count is fixed to zero. `--auto-dry2d` keeps
the physically necessary pre-reaction dry-film path (PolyConf chain packing,
`pdb2gmx`, EM, the first dry anneal, and post-anneal EM), then exits before the
balanced selector. Crosslinker/counterion insertion, specbond reaction
topology, post-reaction cleanup, formal post-crosslink annealing, adaptive
energy search, and crosslinked-candidate selection are recorded as
`not_applicable` and are never called. Accepted output is written to
`make_membrane_uncrosslinked/`, separately from crosslinked products.

## 2026-09-04: PVP lactam versus aromatic-N SMARTS separation

The ordinary PVP input `[*]C(N1C(=O)CCC1)C[*]` exposed an atom-typing
ambiguity rather than a chemical-input or CL&P conflict. Native Foyer assigns
`opls_245` to CH2 adjacent to the tertiary amide type `opls_239` (explicitly
including the NMP environment). An earlier xpoly compatibility overlay had
broadened `opls_908` from tertiary-aliphatic-amine CH2 to any CH2 attached to
an `N;X3`; the PVP lactam atoms consequently matched both `opls_245` and
`opls_908`.

The native `opls_908` definition is restored. Five- and six-membered aromatic
ring-N contexts now use separate Foyer-only carbon/hydrogen aliases that
require the N to have two ring `X3` carbon neighbors. Projection maps those
aliases back to the audited GROMACS `opls_908` and `opls_911` rows, so no new
nonbonded parameter source is introduced. A real PVP typing regression passed
with 53/53 projected atoms and all lactam-adjacent CH2 atoms assigned
`opls_245`; the prior system-181 model also retained 798/798 assignments and
its expected `opls_908/opls_911` projections. The full test suite passed
(`250 passed`).

A separate historical imidazole-series system-181 package was then regenerated
with the new definitions. It retained 758/758 projected atom types, including
57 expected `opls_908/opls_911` carbon/hydrogen projections, confirming that
the narrower aliases preserve the earlier five-membered aromatic-N fix.

The next, independent PVP gate remains blocked: GROMACS bonded-parameter
coverage found 11 unresolved classes (one angle and ten proper torsions) among
119 unique requirements. No RESP or dry-film execution should begin until
those requirements have audited native, transferred, provisional, or fitted
parameter provenance.

This result must not be described as OPLS-AA lacking PVP or lacking the
pyrrolidone chemistry. Stock GROMACS OPLS-AA contains the tertiary-lactam/NMP
core types (`opls_235`, `opls_236`, `opls_239`, and `opls_245`) and many
associated proline/NMP-like bonded terms. Published PVP simulations using
OPLS-derived models also exist. The unresolved tuples instead concern the
polymerized N-vinyl junction, where the lactam nitrogen is attached to a
backbone CH connected to two backbone carbons rather than to the methyl or
simple alkyl environment of NMP. Several unresolved terms may also be an
artifact of projecting that backbone CH to generic `opls_137` / GROMACS class
`CT`. Therefore xpoly must compare a capped PVP oligomer against a documented
PVP OPLS topology or LigParGen/BOSS output before classifying any of the 11
tuples as genuinely absent or starting QM fitting. The start-state-only
`CT_3-N-CT_3` angle should be audited separately from the proper torsions that
also occur in the normal repeat state.

### CL&P onium-nitrogen Lennard-Jones comparison

The vendored CL&P database assigns the same Lennard-Jones parameters to its
dialkylimidazolium `NA`, pyridinium `NAP`, and ammonium/pyrrolidinium `N4`
nitrogen sites: sigma = 3.25 A and epsilon = 0.71128 kJ/mol. These values are
identical to the stock GROMACS OPLS-AA tertiary-amide `opls_239` nitrogen and
the inspected aromatic nitrogen types (`opls_503`, `opls_520`, `opls_537`,
`opls_557`, and `opls_559`). Stock neutral aliphatic amine nitrogens
`opls_900`-`opls_902` use sigma = 3.30 A with the same epsilon. Numerically,
the CL&P onium N LJ site therefore exactly matches the sampled OPLS-AA
aromatic/amide N sites and is only slightly smaller than the aliphatic-amine N
site. This reuse must not be interpreted as equivalence of the chemical atom
types: charges and bonded parameters provide much of the environment-specific
distinction.

The pyridinium case was then narrowed to the exact species discussed by the
user: an N-alkylpyridinium cation formed by bonding pyridine N to an alkyl
carbon. CL&P III assigns that ring nitrogen the dedicated `NAP` type, with
sigma = 3.25 A, epsilon = 0.71128 kJ/mol, and source stock charge +0.15 e.
Thus its LJ parameters exactly equal stock OPLS-AA pyridine N `opls_520` and
tertiary-amide N `opls_239`, while neutral aliphatic tertiary-amine N
`opls_902` has sigma = 3.30 A and the same epsilon. The exact LJ tie does not
make pyridinium chemically interchangeable with either neutral type; CL&P's
ring charges and bonded parameter set must be treated together, while xpoly's
final residue charges remain derived from its constrained RESP workflow.

### Proposed PVP oligomer for force-field diagnosis

The user supplied
`C(N1C(=O)CCC1)(C)CC(N1C(=O)CCC1)CC(N1C(=O)CCC1)C`. RDKit confirms that it
is valid (`C19H31N3O3`, 25 heavy atoms and 56 atoms with explicit hydrogen).
It contains three lactam-substituted backbone methine sites, and the middle
site has both left and right polymer-like neighbours. It is therefore useful
for atom typing and bonded-parameter diagnosis: generate an independent OPLS
topology, then compare only the central repeat and interactions lying wholly
inside its sufficiently complete neighbourhood. Terminal/cap-specific terms
must not be transferred as normal-repeat parameters.

Under the current oriented CRU `[*]C(N1C(=O)CCC1)C[*]`, the supplied molecule
is not the strictly H-capped three-CRU model: its extra `(C)` is a methyl cap
on the left, whereas the rightmost backbone carbon is terminated by H. This
asymmetry does not prevent central-environment typing, but it must be recorded.
For RESP or QM torsion fitting, the intended cap convention and tacticity must
be made explicit; unspecified SMILES stereochemistry is acceptable for atom
typing but insufficient to define a unique stereochemical QM benchmark.

The user corrected the diagnostic oligomer to
`C(N1C(=O)CCC1)CC(N1C(=O)CCC1)CC(C)N1C(=O)CCC1`. RDKit confirms the corrected
structure as valid `C18H29N3O3`, with 24 heavy atoms and 53 atoms after adding
hydrogen. It now contains exactly six backbone carbons and corresponds to the
H-capped three-CRU model `H-[C(N-pyrrolidone)-C]3-H`: the first CU is the
starting state, the middle CU has the complete normal-repeat neighbourhood,
and the third CU is the ending state. This is the appropriate primary model
for ordinary PVP atom typing and bonded-coverage comparison. Stereochemistry
remains unspecified and must be selected only if geometry-sensitive QM
torsion fitting is later required.

### PVP native OPLS-AA assignment probe

At the user's request, tacticity was temporarily excluded from the force-field
coverage decision and the corrected H-capped PVP trimer was compared directly
against Foyer, stock GROMACS `oplsaa.ff`, and the locally installed
LigParGen/BOSS implementation. The chemically specific native GROMACS atom
identities are available: amide carbonyl C/O are `opls_235/opls_236`, tertiary
amide N is `opls_239`, N-linked CH2 is `opls_245`, and N-linked CH bonded to
two carbons is `opls_246`. An xpoly SMARTS definition was added for the blank
Foyer `opls_246` entry. The corrected 53-atom model then typed completely:
normal and end-state backbone `N-CH(-)` atoms became `opls_246`; the start
state `N-CH2-` and lactam-ring N-adjacent CH2 atoms remained `opls_245`.

This exact atom-type assignment does not provide exact stock-GROMACS bonded
coverage. With the native GROMACS bonded classes `CT_3` for `opls_245` and
`CT_2` for `opls_246`, 15 unique records remain unresolved (three angle rows
and twelve proper-dihedral rows, counting distinct atom-type tuples). A
diagnostic remapping of only those two bonded classes to generic `CT` reduced
the coverage result to zero unresolved rows using exclusively numerical
parameters already present in stock GROMACS OPLS-AA. That experiment proves a
fully native-numerical analogue assignment is possible, but it is not an exact
bonded-class match and must not be reported as one.

LigParGen/BOSS successfully processed the same trimer outside the sandbox.
It used the newer tertiary-amide OPLS parameter family 1035-1042 and wrote
explicit per-interaction parameters. Of its 165 proper-dihedral rows, 144 have
a numerical coefficient vector present in the inspected stock GROMACS
`ffbonded.itp`; 21 rows, representing four distinct coefficient vectors, do
not. Published PVP work likewise reports obtaining its OPLS-AA parameters from
LigParGen rather than relying only on untouched stock GROMACS tables. The
auditable choices are therefore: (1) a stock-GROMACS native-parameter analogue
bridge, clearly labelled as a bonded-class analogue transfer, or (2) the newer
LigParGen/BOSS tertiary-amide terms. Strictly exact stock-GROMACS coverage for
this PVP environment is not available without such a transfer.

The user noted from practical experience that this is not an exceptional
case: an OPLS atom identity may be available even though no corresponding
bond, angle, or dihedral row exists for the complete bonded-class tuple in the
target implementation. xpoly must therefore treat atom typing and bonded
parameterization as separate gates. A successful Foyer type assignment proves
the atom identity/nonbonded mapping only; it must never imply bonded coverage.
Missing bonded tuples should be reported explicitly and resolved through a
ranked, auditable policy: exact native row, unambiguous native wildcard,
documented native analogue transfer, reviewed LigParGen/BOSS provisional
parameter, QM fit, or hard failure. The provenance category and the unresolved
original tuple must remain visible even when an analogue makes the topology
runnable.

Before selecting a PVP bonded-parameter fallback, the user proposed a focused
literature search for published OPLS-AA simulations or parameterizations of
molecules and polymers containing an N-substituted 2-pyrrolidone/tertiary
lactam environment similar to the PVP pendant group. The search must separate
poly(N-vinyl-2-pyrrolidone), N-alkyl-2-pyrrolidones, N-vinyl-2-pyrrolidone,
and related cyclic tertiary amides from polyvinylpyridine, which shares the
PVP abbreviation but is chemically unrelated. Priority evidence is a supplied
topology/parameter file or SI table that exposes atom identities and bonded
terms around `backbone-C-N(lactam)`, rather than a paper that merely states
that OPLS-AA was used.

### PVP ACPYPE/GAFF2 completeness probe

The corrected H-capped PVP trimer was independently parameterized with ACPYPE
2023.10.27 using GAFF2. All 53 atoms were typed, and ACPYPE generated 55 bonds,
108 angles, 150 explicit 1-4 pairs, 165 proper-dihedral coefficient rows, and
six impropers. Antechamber, parmchk2, and tleap completed successfully; tleap
reported `Unit is OK`. GROMACS 2024.4 `grompp` found no missing parameters, and
a 5000-step-cap steepest-descent validation converged in 1801 steps to
`Fmax=9.8235 kJ mol^-1 nm^-1`.

This establishes complete runnable GAFF2 coverage, not exact direct database
matching for every torsion. The generated `frcmod` contains no supplemental
mass, bond, angle, or nonbonded entries, but it records several proper
dihedral analogue transfers (mostly parmchk2 penalty 0.0), one default
improper, and one general carbonyl-plane improper with penalty 6.0. Those
provenance records must remain visible. AM1-BCC was used only to make this
standalone probe self-contained; xpoly production should replace those charges
with its constrained RESP result while retaining the audited GAFF2 bonded and
nonbonded assignment.

### Desmond, OPLS, and reusable public parameterization code

The user identified Schrodinger's Desmond as a mature MD system associated
with OPLS assignment. The important architectural distinction is that Desmond
is the simulation engine, while Schrodinger's force-field assignment and Force
Field Builder tools prepare OPLS-parameterized systems. Current commercial
materials emphasize OPLS4/OPLS5 rather than treating the implementation as the
unchanged public-domain OPLS-AA table found in GROMACS. Schrodinger documents
that newer OPLS3/OPLS3e/OPLS4 parameters are encrypted, so their complete atom
typing rules, parameter database, and proprietary assignment implementation
cannot be copied into or redistributed with xpoly.

D. E. Shaw Research does publish the source of `viparr`, a general force-field
parameterization framework for Desmond and Anton, together with `msys` and a
public-force-field repository. This is a useful legal source for studying the
software architecture: separation of chemical templates, atom typing,
parameter tables, assignment plugins, matching precedence, completeness
checks, and provenance. It is not a public replacement for Schrodinger's
encrypted OPLS4 database or Force Field Builder. If licensed Schrodinger tools
are available, xpoly may use them as an optional external backend or as a
black-box comparison oracle, but must not extract and redistribute proprietary
parameter tables. The most transferable design lesson for xpoly is therefore
the parameterization architecture and audit behavior, not the closed OPLS4
contents.

The user does not have a Schrodinger license. Consequently, Schrodinger's
proprietary OPLS4/OPLS5 assignment and Force Field Builder will not be an xpoly
dependency, validation gate, or assumed comparison oracle. The practical
parameterization path remains fully reproducible: public Foyer/GROMACS
OPLS-AA data where adequately covered, ACPYPE/GAFF2 as an alternative backend,
reviewed LigParGen/BOSS transfer where explicitly selected, and QM fitting for
interactions that cannot be supported sufficiently by those sources. Public
Viparr/msys code may still inform xpoly's architecture without importing
closed OPLS data.

The successful PVP GAFF2 probe must not be interpreted as evidence that GAFF2
is intrinsically more accurate than OPLS-AA. It demonstrates automated
coverage and numerical completeness. OPLS was developed and validated as a
coherent family with strong emphasis on conformational energetics and
condensed-phase thermophysical properties; when the target chemistry has
well-supported OPLS parameters, that coherence can be more valuable than a
generic fallback that merely avoids missing tuples. Conversely, GAFF2 is
designed for broad, automatable organic-chemistry coverage, but parmchk2 may
fill gaps using general or analogous terms that require validation. xpoly must
therefore compare evidence quality rather than rank force fields by whether a
topology can be generated: exact/direct coverage, analogue penalties, QM and
experimental validation, and consistency of charges, combining rules, and
1-4 treatment all remain separate audit dimensions.

### External PVP/OPLS literature-search handoff

The user supplied a detailed ChatGPT literature-search handoff focused on true
poly(N-vinyl-2-pyrrolidone), explicitly excluding polyvinylpyridine. Its main
working hypothesis is consistent with xpoly's local probes: the cyclic
tertiary-lactam chemistry has substantial OPLS support, whereas the joined PVP
vinyl-backbone/amide-N environment is the likely source of unresolved or
questionable bonded terms. The handoff identifies Hacioglu et al.
(`10.1021/acs.macromol.6c00276`) as a reported PVP-trimer-to-LigParGen precedent
and Pajzderska et al. (`10.3390/molecules30091909`) as a public PVP
OPLS-AA2005 parameter-table source. Independent checking confirms that the
latter supplementary material advertises atom/charge data plus nonbonded,
bond, angle, and dihedral tables. The former article and availability of its
MD supplementary information are confirmed, but the exact trimer,
LigParGen, and charge-protocol details still need extraction from the SI before
being treated as verified parameter provenance.

An additional machine-readable source omitted from the handoff is the public
LigParGen-author OPLSAA-DB. Its molecule index contains
1-methylpyrrolidin-2-one/NMP (`M_13387`) and two dimethylpyrrolidin-2-one
isomers (`M_101194`, `M_209257`). These entries can directly audit the mature
lactam-ring region but cannot establish PVP-specific backbone terms. The next
high-value task is therefore a three-way mechanical comparison of (1) stock
GROMACS OPLS-AA, (2) the 2025 PVP SI tables, and (3) exact-trimer LigParGen,
with NMP database entries used only as local lactam controls. GAFF2 remains a
complete alternative backend, not a reason to abandon this OPLS provenance
investigation.

The term `stock GROMACS OPLS-AA` is fixed to mean the force-field distribution
shipped under the selected GROMACS installation's `share/top/oplsaa.ff/`, not
LigParGen, Schrodinger OPLS2005, or an xpoly overlay. OPLSAA-DB is a separate
Apache-2.0 public repository maintained by a LigParGen author. It contains
hand-built/LigParGen-derived parameter and topology archives for 464 molecules
and multiple simulation formats. It may be integrated into xpoly as a pinned,
optional, provenance-bearing reference backend, but must not be silently
merged into the stock GROMACS tables. The intended lookup order is stock exact
or unambiguous wildcard first, then exact locally equivalent OPLSAA-DB
fragments, then documented analogue/LigParGen transfer, and finally targeted
QM. Each imported numerical term must retain database molecule ID, repository
revision, source atom mapping, functional-form/unit conversion, and matching
scope. OPLSAA-DB charges must not replace xpoly constrained RESP charges by
default.

The user consequently decided to set the GAFF2 PVP simulation aside for now.
This means GAFF2 is not selected as the production PVP force field; the
successful ACPYPE topology and EM are retained as a runnable control and
fallback rather than discarded. The active PVP parameterization path returns
to OPLS provenance reconstruction and targeted validation using stock GROMACS
OPLS-AA, public NMP controls, the published PVP parameter tables, and the exact
PVP-trimer LigParGen result. Only genuinely uncertain PVP-specific backbone or
N-adjacent torsions should proceed to QM scanning.

### Verified force-field workflow in the 2026 thionation paper

The force-field acquisition procedure in Hacioglu et al., *Thionation of
Structurally Isomeric Polymers for Tuning the Thermoresponsive Behavior*
(`10.1021/acs.macromol.6c00276`) has now been checked directly against the
open-access article rather than inferred from a search report. For each
polymer, the authors built a small trimer containing the experimentally used
terminal groups and the relevant central repeat unit. They made separate
nonthionated and thionated trimers, optimized each structure with ORCA 5 at
B3LYP/6-311(G), and submitted the optimized structures to LigParGen to obtain
OPLS-AA atom types and force-field parameters. They did not retain
LigParGen's default 1.14*CM1A charges: additional M06-2X/cc-pVDZ calculations
provided Hirshfeld populations, which were converted to 1.20*CM5 charges.

An in-house script converted the modified LigParGen GROMACS output into
polyply definitions for each repeat and terminal residue. Open-valence
fragment net-charge residuals were corrected by evenly distributing the
excess charge. The central residue of the trimer was then used as the building
block for extended 30-mer chains; terminal groups were retained as separate
building blocks. Desired thionation degrees were represented by probabilistic
selection of ordinary versus thionated repeat states during chain generation.

This literature workflow supports xpoly's neighborhood-model principle:
parameterize an internal CU in a chemically complete oligomer and project the
central CU back to a residue template. It does not justify silently replacing
xpoly's constrained RESP protocol with CM5, nor does it prove that all
LigParGen torsions are accurate for every new polymer. In xpoly terminology,
LigParGen supplies an OPLS-AA candidate parameter set, QM supplies the charge
model, and graph projection plus coverage/provenance audits must preserve
cross-residue bonded terms. Ordinary and thionated CUs must be represented as
distinct residue states.

The user correctly emphasized that this paper did not obtain its polymer
parameters by limiting assignment to the stock GROMACS `oplsaa.ff` tables.
It used LigParGen/BOSS to generate an OPLS-AA-family parameterization in
GROMACS format, and then replaced LigParGen's default 1.14*CM1A charges with
QM-derived 1.20*CM5 charges. Therefore, `OPLS-AA-family parameterization`,
`LigParGen-generated OPLS-AA`, and `stock GROMACS OPLS-AA coverage` must remain
distinct provenance categories in xpoly. LigParGen output is not arbitrary,
but neither should it be reported as a native GROMACS parameter merely because
the resulting topology can be run by GROMACS.

### Assessment of BOSS/LigParGen accuracy

BOSS should be regarded as the reference implementation and parameter library
for the Jorgensen OPLS family, not as a black box that makes every generated
parameter accurate. Its molecular-mechanics and Monte Carlo machinery is
mature, and the original OPLS-AA parameterization has strong validation within
its fitted chemical domain: published torsions were fitted to QM rotational
profiles and condensed-phase nonbonded terms to liquid densities and heats of
vaporization. LigParGen is therefore a defensible OPLS-AA parameter source for
well-represented small-organic functional groups.

The important residual uncertainty is chemical coverage and transferability,
not whether BOSS evaluates the specified functional form correctly. A complete
LigParGen topology may contain direct database terms, broad atom-class terms,
or analogue transfers; completeness alone does not demonstrate that a novel
polymer backbone, charged covalent junction, thioamide, or unusual torsion lies
inside the validated OPLS domain. CM1A/CM1A-LBCC charge uncertainty is another
separate issue, and the 2026 thionation paper itself replaced those charges
with 1.20*CM5. For xpoly, BOSS/LigParGen should consequently be classified as a
high-confidence source for exact covered chemistry, a reviewed candidate for
documented analogue transfer, and a trigger for targeted QM validation when
the local environment or torsional profile is novel.

The current xpoly default force-field path was reconfirmed as follows:
complete CRU-neighborhood structures are typed by Foyer; exact corresponding
rows in the GROMACS-distributed `oplsaa.ff` define nonbonded values and bonded
classes; native GROMACS tables and unambiguous wildcard rules supply bonded
parameters; and xpoly constrained RESP supplies residue charges. This default
must remain distinct from the graph-gated CL&P ionic extension and from the
explicitly requested LigParGen provisional missing-bonded-term fallback. The
LigParGen fallback does not replace Foyer atom types, nonbonded parameters, or
RESP charges.

The user selected source coherence as the first requirement for the proposed
LigParGen mode. A complete, reproducible LigParGen/BOSS baseline is preferable
to assembling atom types, bonded terms, and nonbonded terms opportunistically
from unrelated sources, even though common provenance does not itself prove
that every transferred torsion is accurate. QM torsion checks should be a
subsequent validation/refinement layer over that coherent baseline. They
should not cause silent mixing of parameter families during initial topology
construction. Reports must distinguish `internally coherent and runnable`
from `torsion-validated for the target chemical environment`.

### Proposed full LigParGen force-field backend

The user proposed adding a separate LigParGen mode in which the complete force
field comes from one internally coherent LigParGen/BOSS assignment instead of
using LigParGen only to fill missing bonded terms in the Foyer plus stock
GROMACS path. This should be implemented as a distinct backend, not as another
implicit fallback. A strict `ligpargen-full` backend would make BOSS/LigParGen
authoritative for atom types, Lennard-Jones terms, bonds, angles, proper and
improper torsions, pair generation, OPLS combination rules, and the selected
LigParGen charge model. If xpoly constrained RESP or another QM charge model
replaces CM1A, the result must be labeled a separate hybrid charge variant,
not described as entirely LigParGen-derived.

The backend should parameterize chemically complete oligomer/neighborhood
models, project only graph-identified central CU/state atoms and cross-residue
interactions into RTP/topology definitions, and verify numerical equivalence
after conversion to GROMACS units and functional forms. It must also preserve
the approximately 200-atom LigParGen input limit, reject unresolved mapping or
conflicting overlapping models, and emit per-parameter BOSS/LigParGen
provenance. The existing Foyer plus native-GROMACS backend and validated
results must remain unchanged.

The first strict LigParGen-backend target is fixed as ordinary
poly(N-vinyl-2-pyrrolidone) with five chains and DP 121. It has no branching
residue, crosslinker, crosslinks, or counterions. Its final atom types,
nonbonded terms, bonded terms, proper/improper terms, OPLS 1-4 conventions,
and baseline charges are to come from one LigParGen/BOSS parameterization
path. The neutral default charge model will be LigParGen `CM1A-LBCC`; an
xpoly RESP replacement, if later tested, must be labeled a separate hybrid
mode rather than `ligpargen-full`. Foyer and stock GROMACS OPLS-AA may be used
only for comparison audits in this run and must not silently supply final
parameters.

### 2026-09-04: `ligpargen-full` implemented and validated on PVP

The independent `ligpargen-full` backend is implemented without changing the
default Foyer plus native-GROMACS plus constrained-RESP path. For ordinary PVP
`[*]C(N1C(=O)CCC1)C[*]`, xpoly constructs a complete START-NORMAL-END trimer,
runs LigParGen/BOSS once with neutral `CM1A-LBCC`, maps all results back by
molecular-graph isomorphism, and writes a minimal GROMACS force field. Foyer
typing remains comparison-only and is not consumed by this backend.

The validation model contains 53 atoms, 55 bonds, 108 angles, 165 proper
torsions, 6 impropers, and 150 LigParGen 1-4 pairs. GROMACS 2024.5 `pdb2gmx`
reproduced those counts exactly with net charge zero. `grompp` accepted the
topology and reported `fudge = 0.5`, 1431/1431 nonbonded combinations, and
1431/1431 1-4 combinations. Validation caught one initial conversion defect:
the generic RTP improper setting requested function 1 while LigParGen supplied
function 4. The full backend now preserves function 4.

The raw LigParGen trimer charge partitions were not individually integral for
START, NORMAL, and END. xpoly therefore records and applies a uniform per-atom
residue closure to each declared CU target. It is labeled
`ligpargen_cm1a_lbcc_residue_charge_closure`, never ORCA RESP. A fresh
one-command smoke test completed chemical input through force-field packaging,
and the complete xpoly test suite passed 253 tests.

The downstream PVP PolyConf test is a separate geometry issue: assembly of 121
residues proceeded, but its final stochastic dihedral solver did not find an
accepted conformation in the current single attempt. This must be addressed
before claiming a complete five-chain dry membrane; it is not a missing-force-
field-parameter failure.

The user then clarified that RESP charges should remain available. Accordingly,
`ligpargen-full` now describes the source of atom typing, LJ, bonded terms,
functional forms, and OPLS 1-4 conventions, while charge source is an explicit
orthogonal option. The default is `--ligpargen-charge-source resp`: after the
LigParGen bonded-coverage gate passes, xpoly performs its normal constrained
CU/state RESP workflow and replaces only RTP charge columns. The options
`cm1a-lbcc` and `cm1a` preserve a fully LigParGen-derived charge baseline.
Audits must state both the force-field backend and active charge source.

### 2026-09-05: explicit residue-context parameters for `ligpargen-full`

The user identified that a global `ligpargen_bonded.itp` lookup is not strict
enough for the full backend. Two interactions may share a coarse displayed
class such as `CT-CT` while LigParGen/BOSS assigns different numerical values
in different residue environments. Collapsing those occurrences into one
global class row could silently select the wrong parameter.

The `ligpargen-full` implementation was therefore changed from type-based
global lookup to occurrence-level RTP projection. Every source bond, angle,
proper, and improper retains its LigParGen atom identity, function, numerical
coefficients, owning residue, and provenance. The numerical parameters are
written directly in the START/NORMAL/END RTP entries; cross-residue terms use
`-ATOM` and `+ATOM`. The generated `ffbonded.itp` deliberately contains no
lookup rows. Atom types and LJ remain LigParGen-derived, while the independent
charge-source option still permits xpoly constrained RESP.

An actual PVP START-NORMAL-END test exposed one GROMACS detail: for the proper
that spans previous, current, and next residues, `pdb2gmx` retained the explicit
RTP RB term but also generated one parameter-free duplicate. A strict
post-`pdb2gmx` gate now removes such a row only when the identical atom quartet
has an explicit numerical function-3 term. Any other parameter-free bond,
angle, proper, or improper is a hard failure; stock GROMACS bonded fallback is
not permitted.

After that deterministic cleanup, the PVP topology matched the original
LigParGen ITP exactly: 55 bonds, 108 angles, 165 proper RB torsions, 6
impropers, and 150 pairs, with no missing or additional parameter signatures.
A 121-residue PVP chain also passed the explicit topology gate; 119 provable
`pdb2gmx` duplicate proper rows were removed and no unresolved lookup-only
interaction remained. `grompp` accepted the explicit trimer topology. The
default Foyer plus native-GROMACS backend was not changed.

The parameterization neighborhood was subsequently strengthened from three to
five CRUs: `START-NORMAL-NORMAL(center)-NORMAL-END`. This prevents the reusable
NORMAL residue from being parameterized against an END neighbor. Interactions
from all three NORMAL windows are canonicalized by residue-relative atom names;
they are collapsed into one RTP row only when the LigParGen function and every
numerical coefficient agree. Conflicting contexts are a hard failure.

For PVP the five-CRU source contains 87 atoms, 91 bonds, 180 angles, 281 proper
RB terms, and 10 impropers. The three-window consensus projects to the expected
53-atom START/NORMAL/END templates containing 55 bonds, 108 angles, 165 propers,
and 6 impropers. An actual LigParGen/BOSS run succeeded. GROMACS reproduced the
projected trimer exactly, including 150 1-4 pairs. A 121-residue chain then
passed with 2179 bonds, 4356 angles, 7009 propers, 242 impropers, and 6404 1-4
pairs; 119 provable lookup-only proper duplicates were removed. `grompp`
accepted both validation topologies.

The post-`pdb2gmx` gate now expands the RTP and compares atom-indexed functions
and numerical parameters against the final topology, in addition to rejecting
lookup-only terms. It independently derives the graph-distance-three pair set
and requires exact equality with `[ pairs ]`. The same gate runs for fresh and
checkpoint-resumed first-dry relaxation. Models whose complete five-CRU
neighborhood exceeds the LigParGen atom limit still fail closed; a full-backend
overlapping-fragment replacement remains future work rather than an implicit
fallback.

### 2026-09-05: disable `pdb2gmx` proper generation for `ligpargen-full`

Because the strict LigParGen-full RTP already contains every proper torsion as
an explicit numerical interaction, its `[ bondedtypes ]` setting now uses
`all_dihedrals=0`. This disables only `pdb2gmx` generation of additional proper
dihedrals. Explicit LigParGen proper terms, explicit impropers, `nrexcl=3`,
`HH14=1`, and LigParGen `gen-pairs=yes` behavior remain active. The Foyer plus
native-GROMACS backend is unchanged.

The change was tested on the real 121-residue PVP chain without applying the
old duplicate-row filter. `pdb2gmx` produced 2179 bonds, 4356 angles, 7009
proper RB torsions, 242 impropers, and 6404 1-4 pairs. The strict topology gate
found zero lookup-only rows and zero removed duplicates; RTP-expanded expected
and topology-observed interaction counts were identical, including all 6404
1-4 pairs. Stock GROMACS bonded fallback was not used. `grompp -maxwarn 0`
passed, and GPU steepest-descent EM converged to Fmax 942.82 kJ mol-1 nm-1 in
436 steps. The full xpoly test suite passed with 264 tests.

The user emphasized that disabling `pdb2gmx` proper generation is valid only
when the RTP is complete for both intra-residue and inter-residue bonded
interactions. A direct audit of the PVP RTP found 2 cross-residue bond rows, 12
cross-residue angle rows, and 33 cross-residue proper rows, all with explicit
LigParGen numerical parameters. It contained no cross-residue improper because
the LigParGen five-CRU source has no such interaction for PVP; all 10 source
improper occurrences were retained through residue-state consensus as 6 RTP
rows. The projection code nevertheless supports graph-centered cross-residue
impropers and has a unit fixture using a `-ATOM` reference. Completeness is
established by two fail-closed gates: every five-CRU source occurrence must be
consumed by RTP projection, and the expanded RTP interaction and 1-4 pair sets
must exactly equal the final topology.

### 2026-09-05: prevent compatibility-charge misclassification

A packaging test revealed that regenerating `ligpargen-full` after an executed
CU/state RESP calculation could overwrite the real RESP audit and charge table
with temporary LigParGen compatibility-charge records. Those records could
then be mislabeled as xpoly constrained RESP. For PVP this produced a topology
charge of -0.0005165 e per 121-CU chain after `pdb2gmx` serialization, whereas
the original executed-RESP topology was neutral.

The backend now preserves an existing successful, executed `cu_state_qm_resp`
audit and charge table when regenerating LigParGen parameters. RESP projection
also fails closed unless the audit proves an executed CU/state QM RESP stage,
and it explicitly rejects `ligpargen_*` compatibility charge sources. The
formal portable PVP bundle was rebuilt from the real constrained-RESP table
with `all_dihedrals=0`; its single-chain charge is -1.67e-16 e and its inferred
five-chain charge is -8.33e-16 e, both zero to numerical precision.

The corrected neutral topology was then used to repeat the full three-stage
PVP DP121 energy minimization on one GPU and eight CPU threads. The first
steepest-descent stage reached Fmax 702.45, the second reached 81.42, and the
final L-BFGS stage reached 48.04 kJ mol-1 nm-1 with potential energy 5328.97
kJ/mol. The final 2179 bonds span 0.10728-0.16161 nm, with no bond longer than
0.20 nm. The preferred result and its audit are stored in the portable PVP
bundle as `PVP_DP121_corrected_RESP_reoptimized.gro` and
`corrected_resp_reoptimization_audit.json`.

The correction was generalized at the RTP-generation boundary. Every
LigParGen-full residue state is quantized to six decimal places before writing,
then corrected in integer micro-electron units to its declared charge. Atoms
with equal pre-quantization charges form one adjustment group and remain equal.
If no groupwise correction can close the charge, generation fails rather than
emitting a fractional-charge polymer. The same gate is applied when executed
xpoly RESP charges replace LigParGen charges. Together with
`all_dihedrals=0`, this makes both bonded-term ownership and topology-serialized
charge closure properties of the generator rather than PVP-specific edits.

### 2026-09-06: distinguish physical caps from ordered CRU blocks

For the newly discussed multiblock polymer, the long right-hand structure is
not a RESP cap. It is a real terminal oligomer made from 12 repetitions of
`[*]C(=O)OCCCCCCO[*]`. The preceding complex CRU contains 16 ordered CUs and
is repeated nine times. Representing the 12-unit terminal oligomer as one
`ending_cap` is chemically possible but obscures residue reuse, atom typing,
RESP-state reuse, topology generation, and the actual polymer architecture.

The agreed direction is to add an ordered multiblock input layer. Conceptually,
one chain is described as `CRU0 x 9 -> CRU1 x 12`, where `CRU0` is the supplied
16-CU complex CRU and `CRU1` is the one-CU carbonate repeat. The physical
starting cap remains `OCCCCCCO[*]`, while the physical ending cap becomes `H`
because the final `CRU1` terminates as an alcohol after hydrogen capping.
Physical caps remain distinct from artificial RESP boundary caps.

A proposed shell-facing form is `--CRU0 ... --CRU1 ... --CRU-count 9 12`.
Internally this must be normalized to an ordered list of block records, each
containing a CRU definition and repeat count. The total CU count is then derived
as `9 * 16 + 12 * 1 = 156`, and must not be confused with either block repeat
count. Existing single-`--CRU` input remains backward compatible as one block.
Terminal residue states occur only at the first CU of the first block and the
last CU of the last block; block junctions are ordinary inter-CU connections,
not chain termini.

### 2026-09-06: ordered multiblock implementation and two-backend acceptance test

`xpoly_mainline_20260902` now accepts shell-safe indexed blocks such as
`--CRU0 ... --CRU1 ... --CRU-repeat 9 12`, with matching indexed CU-charge and
RESP-cap groups. These inputs are normalized into a reusable CU library, an
ordered block list, a fully expanded per-chain sequence, explicit block
junctions, and unique START/END assignments. Legacy single-`--CRU` input
remains supported. The acceptance architecture expands to exactly 156 CUs:
the 16-CU CRU0 repeated nine times followed by the one-CU CRU1 repeated twelve
times. There is one CRU0-to-CRU1 junction between chain CU indices 143 and 144.

Physical chain caps are now distinct from artificial RESP boundary caps. The
final physical starting cap used in the acceptance run is
`[*]C(=O)OCCCCCCO`, exactly as supplied by the user, and the physical ending
cap is H. Under xpoly's documented orientation this creates a direct single
bond between the starting-cap carbonyl carbon and the first CU carbonyl carbon.
That oxalyl-like `C(=O)-C(=O)` junction is retained but flagged for explicit
chemical confirmation; xpoly does not silently reverse the cap.

Directional RESP caps were selected from actual neighboring port chemistry.
Carbonate CUs use `[CO[*],[*]C(=O)OC]`; the two hard diamide CUs use
`[CO[*],[*]NC]` and `[CN[*],[*]OC]`; the diamine and terminal diol CUs use
`[COC(=O)[*],[*]C(=O)OC]`. All used port-adjacent element contexts match.
State/context equivalence reduces the 156-CU chain to seven RESP models with
52, 34, 54, 24, 54, 34, and 28 atoms. These are planned inputs only: no QM
RESP calculation was launched after the bonded-parameter preflight failed.

The Foyer typing stage completed with 470 projected atoms and zero missing
types. The native GROMACS OPLS-AA bonded-coverage gate then rejected the model
with 13 unresolved unique requirements, chiefly carbonate and urea/diamine
bonded classes. The `C_2-C_2` family additionally exposes the exact supplied
physical starting-cap junction. This route therefore has successful atom
typing but cannot yet produce a production force-field package.

The independent strict LigParGen-full route was also executed. Its generalized
multiblock implementation builds chemically completed, overlapping local
fragments at radii 2 through 7, enforces the 200-atom limit, and requires at
least two numerically consistent overlap observations before accepting a
central interaction. All six fragments for the first carbonate state failed
inside BOSS before `plt.pdb` was produced. An independent dimethyl-carbonate
probe failed at the same BOSS parameter-assignment stage, demonstrating a
LigParGen/BOSS carbonate-coverage limitation rather than an atom-count or
xpoly graph-mapping failure.

The required workflow order is therefore confirmed as atom typing, bonded
coverage, RESP, packaging, PolyConf, and `pdb2gmx`. Running the seven expensive
RESP jobs before either backend has a complete bonded model would hide the
scientific blocker and waste compute. At present neither requested backend can
honestly reach force-field packaging, PolyConf topology construction, or
executed `pdb2gmx` for this exact chemistry. The next decisions are to confirm
or correct the physical starting-cap orientation and to authorize a validated
additional parameter source or targeted QM fitting for the unresolved bonded
interactions.

A non-overwriting second real run was then generated in
`runs/block_polymer_acceptance_20260906_v2`. It reproduced all architecture,
RESP-model, Foyer, native-GROMACS, and LigParGen results and included the new
physical-cap chemistry warning in the generated audit. The 13 native bonded
gaps divide into 8 unique requirements associated with the supplied
carbonyl-C/carbonyl-C starting junction and 5 unique bulk-chain requirements.
The final full regression suite, including explicit three-block ordering and
physical-cap risk tests, passed 274 tests.

A separate cap-orientation probe changed only the physical starting cap from
`[*]C(=O)OCCCCCCO` to `OCCCCCCO[*]`. It preserved complete Foyer typing and
reduced native bonded gaps from 13 to 5 unique requirements. Thus all 8
cap-associated gaps are caused by the direct carbonyl-carbon junction, while
the remaining 5 requirements and 402 occurrences are intrinsic to the bulk
carbonate and urea/diamine chain chemistry. This probe is diagnostic and does
not silently replace the user's final cap input.

### 2026-09-06: final two-backend multiblock acceptance

The earlier blocker report above records an intermediate state and is now
superseded by the completed acceptance runs. A canonical local atom namespace
was added for chemically identical CU graphs occurring at different flattened
CU indices. This fixed the CRU0-to-CRU1 carbonate junction without merging
chemically different START/NORMAL/END or neighbor-context states.

Seven gas-phase GPU4PySCF B3LYP models completed and produced 470 constrained
RESP charge rows with no uncovered atoms. The Foyer/GROMACS route and strict
LigParGen-full route use byte-identical normalized chemistry and constrained
RESP files. Directional RESP-cap design remains based on actual left/right
neighbor chemistry and is recorded in `directional_resp_cap_design_audit.json`.

The Foyer route typed all atoms. Stock GROMACS OPLS-AA alone retained 13
unresolved unique bonded requirements, so the tested runnable package uses ten
explicit LigParGen provisional overlap-consensus rows. It passes real
`pdb2gmx` and `grompp`, but correctly remains non-production-ready because of
that parameter provenance caveat.

The strict LigParGen-full route consumes only LigParGen/BOSS nonbonded and
bonded parameters plus xpoly constrained RESP charges. Its real 156-residue,
3708-atom PolyConf chain passes 155/155 inter-residue bonds, integer charge,
`pdb2gmx`, and `grompp`. The explicit topology gate proves exact counts for
3743 bonds, 7085 angles, 10039 proper dihedrals, 211 impropers, and 9931
graph-derived 1-4 pairs. A false improper mismatch was fixed by recognizing
that `pdb2gmx` may serialize the same function-4 quartet in complete reverse
order; arbitrary center-changing permutations remain disallowed.

The complete acceptance record is
`MULTIBLOCK_TWO_BACKEND_ACCEPTANCE_20260906.md`. The full regression suite is
289 passed. The exact supplied starting cap still creates an oxalyl-like
carbonyl-C--carbonyl-C junction and remains explicitly flagged for user
chemistry confirmation rather than being silently reversed.

## 2026-09-06: corrected physical cap and two-backend rerun

- The intended physical starting cap is `OCCCCCCO[*]`; the earlier
  `[*]C(=O)OCCCCCCO` trial had the attachment direction reversed and created
  an unintended carbonyl-C--carbonyl-C junction. Its acceptance report is now
  explicitly marked superseded.
- Repeating the ordered `CRU0 x 9 -> CRU1 x 12` architecture gives 156 CUs.
  The corrected PolyConf chain contains 3706 atoms and all 155 expected
  inter-residue bonds.
- Recomputing RESP is acceptable and preferred whenever the represented
  chemical environment changes. Here the changed 50-atom START model was
  recomputed with gas-phase GPU4PySCF B3LYP Opt/Freq and ESP. Six unaffected
  models were reused only after their equivalence keys and generated initial
  XYZ files were both identical; this is recorded in a separate audit.
- The corrected constrained RESP result has 468 projected rows and zero
  uncovered atoms. The Foyer/GROMACS and LigParGen-full routes use the same
  constrained RESP file.
- Foyer plus stock GROMACS OPLS-AA initially misses five unique bonded
  requirements. Four provisional LigParGen/BOSS overlap-consensus rows make
  it runnable, but this remains an explicit production caveat.
- Strict LigParGen-full passes source isolation, real PolyConf/pdb2gmx/grompp,
  and exact RTP/topology interaction and 1-4-pair equivalence with no missing
  or extra entries.
- Current acceptance covers force-field packages and real one-chain topology
  probes, not full packing or MD.

## 2026-09-06: first-shell RESP-cap gate and authoritative two-backend result

- The directional RESP-cap check now requires the attachment atom to match
  every actually used neighbor context in element, formal charge,
  hybridization, aromaticity, attachment bond orders, and heavy-atom first
  shell. Matching only the adjacent element is no longer accepted.
- The resulting distinctive cap corrections are: CU11 right
  `[*]C(=O)NC`, CU13 left `CNC(=O)[*]`, CU13 right `[*]C(=O)NC`, and CU15
  left `CNC(=O)[*]`. The complete per-CU table remains auditable in
  `runs/block_polymer_context_caps_foyer_gromacs_20260906/directional_resp_cap_design_audit.json`.
- Eight fresh gas-phase GPU4PySCF B3LYP RESP models were run with 50, 34, 35,
  54, 26, 54, 35, and 28 atoms. All Opt/Freq gates passed. The aggregate
  constrained fit has 468 charge rows, zero uncovered atoms, and maximum
  constraint residual `1.1102230246251565e-15 e`.
- The 54-atom `cu_state_005_resp` numerical L-BFGS-B fit stopped abnormally
  after the expensive QM stages had completed. A new exact-Hessian convex
  `trust-exact` fallback recovered the fit from saved density without
  repeating SCF. The recovery reached maximum absolute gradient
  `3.154e-11`.
- CPU fallback for that model was not used because PySCF estimated about
  35.6 GB for its temporary Hessian HDF5 file. Conservative `/tmp` cleanup
  removed only user-owned `xpoly_*` directories, released about 2.8 GB, and
  left unrelated user/system temporary data untouched.
- Foyer plus GROMACS OPLS-AA types all atoms and reaches 193/193 bonded
  requirements after four explicit provisional LigParGen/BOSS
  overlap-consensus rows resolve five context-distinct gaps. Its real
  3706-atom PolyConf chain passes 155/155 inter-residue bonds, `pdb2gmx`, and
  `grompp`; the route remains a production caveat because of the provisional
  rows.
- Strict LigParGen-full plus the same xpoly RESP charges is production-ready
  under its documented validation scope. Its real PolyConf probe passes and
  exactly reproduces 3741 bonds, 7082 angles, 10035 proper dihedrals, 210
  impropers, and 9927 1-4 pairs, with no GROMACS bonded fallback.
- The topology probe now creates a 1.2 nm-clearance cubic parameter-check box
  before `grompp`, so a tiny single-chain coordinate box cannot generate a
  false force-field failure.
- A future improvement may infer candidate directional RESP caps from the
  post-typing CU-neighbor graph and the same first-shell signature. Manual
  `--resp-cap` input must remain available as an auditable override. Automatic
  cap generation was deliberately not implemented in this run.
- The authoritative report is
  `FIRST_SHELL_RESP_CAP_TWO_BACKEND_ACCEPTANCE_20260906.md`; both earlier
  2026-09-06 acceptance reports are retained but explicitly superseded.

## 2026-09-06: LigParGen-full single-chain minimization probe

- The accepted 156-CU, 3706-atom PolyConf chain was copied into the new,
  non-overwriting directory
  `runs/block_polymer_context_caps_ligpargen_full_chain_em_20260906` and
  minimized using the strict LigParGen-full topology and xpoly constrained
  RESP charges.
- GROMACS 2024.4 ran on 16 CPU threads because the NVIDIA driver was not
  accessible from the execution context. PME electrostatics and unconstrained
  coordinates were retained.
- Steepest descent reduced the potential energy from approximately
  `5.138e6` to `-1.592e4 kJ/mol` and converged to `Fmax=381.05` in 276 steps.
  Polak-Ribiere conjugate gradient then converged to `Fmax=96.08` and
  `Epot=-1.7919e4 kJ/mol` in 101 steps.
- The final structure preserves all 3706 atoms, 156 residues, and 155
  inter-residue bonds. Across all 3741 explicit bonds, the largest deviation
  from the LigParGen equilibrium length is 0.00353 nm (2.66%); no bond differs
  by more than 0.02 nm or 15%.
- The final structure is `optimized_chain.gro`, with a visualization copy
  `optimized_chain.pdb`; complete numerical results are recorded in
  `optimization_audit.json`.

## 2026-09-06: dry2d pre-crosslinker-insertion handoff boundary

- A soft-potential-only handoff is insufficient because LAMMPS cleanup starts
  after reaction application. The transferable prerequisite is the complete
  uncrosslinked dry-film path: bonded coverage, RTP-matched PolyConf templates,
  audited one-chain construction, rigid whole-chain packing, uncrosslinked
  topology, first-dry EM/formal 11 ns annealing/post-EM, and balanced v5
  endpoint selection.
- This pre-insertion stage contains no newly added chloride ions and no
  crosslinker residues. It stops after an accepted `selected_pairs.csv`, before
  precursor-to-product residue changes, linker placement, reacted specbond,
  InterMol/LAMMPS cleanup, or post-crosslink annealing.
- Current `dry2d-build` does not expose this exact stop point: after an accepted
  selector it immediately invokes the raw all-atom reaction builder. A strict
  pre-insertion run must call the existing stage functions individually or add
  a tested, chemistry-independent `--stop-after balanced-selector` option.
- The complete handoff and a prompt for another Codex window are recorded in
  `docs/dry2d_pre_crosslinker_insertion_handoff_20260906.md`.

## 2026-09-07: adaptive multicycle annealing handoff

- The transferable dry2d guidance must also include the post-crosslink
  adaptive annealing stage. It starts only after reaction application,
  counterion insertion, cleanup, and formal post-crosslink annealing; it does
  not alter the pre-insertion handoff boundary.
- Each additional cycle is the validated four-phase 6 ns schedule: 2 ns heat
  at 1 fs, 1 ns at 1500 K and 1 fs, 2 ns cool at 1 fs, and 1 ns at 300 K and
  2 fs. The three high-temperature/ramp phases must not be changed back to
  2 fs because the real candidate00 run demonstrated LINCS instability.
- Every cycle endpoint is quenched by the same unconstrained EM. Only valid,
  converged quench energies are compared. The default stop rule is at least
  three cycles, at most ten, and two consecutive cycles without a decrease
  greater than `0.001 kJ mol^-1 atom^-1` relative to the best accepted energy.
- The selected result is `best_observed_minimum`, not necessarily the last
  cycle and not a claimed mathematical global minimum. Geometry and membrane
  uniformity are reevaluated after energy selection rather than used as the
  annealing stop metric.
- Detailed execution, resume, audit and final-QC instructions plus a prompt for
  another Codex window are recorded in
  `docs/adaptive_multicycle_annealing_handoff_20260907.md`.

### 2026-09-07 correction: anneal the final product once per workflow branch

- An intermediate interpretation that would have applied energy-saturation
  annealing both before and after crosslinking was incorrect and is superseded.
- The correct rule is product-oriented. In ordinary/non-crosslinked mode, the
  uncrosslinked membrane is the final product and receives adaptive multicycle
  annealing after first-dry relaxation. In crosslinked mode, the uncrosslinked
  film is only an intermediate selector source and retains the established
  single 11 ns first-dry relaxation; adaptive multicycle annealing runs only on
  the final crosslinked membrane after reaction, neutralization, cleanup and
  formal post-crosslink annealing.
- The current implementation already integrates the crosslinked final-product
  search. Ordinary mode currently clears `anneal_until_energy_saturated` and
  returns immediately after first-dry relaxation, so ordinary final-product
  orchestration is the remaining extension. The energy-search engine itself
  can already consume the first-dry GRO/CPT/topology and baseline EM through
  explicit inputs.
- The ordinary final membrane should retain the first-dry in-plane target of
  280 bar for its standardized C-rescale cycles. The validated crosslinked
  final-product search remains at 100 bar. These are alternative workflow
  branches, not two searches applied to one membrane.

### 2026-09-07 clarification: current external target is intentionally non-crosslinked

- The membrane being handed to the other Codex dialogue is intentionally a
  non-crosslinked final membrane, not merely an uncrosslinked structure waiting
  for a later reaction and not a pre-crosslink intermediate.
- Therefore its continuation excludes crosslink selection/insertion,
  `specbond.dat`, counterion insertion, and post-crosslink cleanup.
- After the established first-dry construction and relaxation, run adaptive
  multicycle annealing directly on this uncrosslinked final product, retain the
  lowest valid post-quench potential-energy structure, and then run final
  geometry and membrane-uniformity QC on that selected structure.
- Instructions passed to another Codex dialogue must be self-contained in the
  prompt. That dialogue should not need to read either handoff document merely
  to understand and execute the adaptive multicycle annealing procedure.

### 2026-09-07 post-quench energy plot for the validated candidate00 run

- The authoritative saturation audit from the previous 32,360-atom candidate00
  run was used to plot post-quench EM potential energy against annealing cycle.
- Valid energies for cycles 2 through 6 are -449561.78, -447572.69,
  -450054.25, -449860.56, and -442921.69 kJ/mol, respectively. Cycle 4 is the
  best observed minimum; cycle 6 satisfies the configured two-cycle patience
  stop after cycles 5 and 6 fail to improve the historical minimum.
- PNG, PDF, and CSV outputs are under
  `../xpoly_mainline_20260828/runs/181_adipate_b3lyp_v3_dry2d_retry_20260830/annealing_energy_search/analysis_plots/`.

### 2026-09-08 proposed codebase consolidation order

- The current baseline contains about 52,389 Python source lines and passes
  all 292 tests. The consolidation should therefore be behavior-preserving
  refactoring, not a clean rewrite.
- The first architectural target is a versioned, typed domain model for
  chemical input, polymer architecture, residue states, reaction chemistry,
  charge models, force-field provenance, and physical target systems. Current
  cross-stage dictionaries should be migrated behind adapters rather than
  changed everywhere at once.
- The second target is a resumable stage graph with explicit input/output
  contracts, content fingerprints, prerequisites, status, and gates. It should
  support `--until`, `--from`, `--resume`, and `--dry-run`, and should express
  ordinary non-crosslinked and crosslinked membranes as explicit branches.
- The largest orchestration files should then be decomposed without changing
  behavior: `dry2d_integrated.py` (5,851 lines), `copolymer_input.py` (3,393
  lines), and `cli.py` (2,844 lines). Existing chemistry algorithms remain
  callable through compatibility wrappers while each stage is extracted.
- Production code must stop importing system-specific helpers. In particular,
  dependencies from `ligpargen_full.py` and `reaction_application.py` into
  `system181_*` code should be replaced by generic residue-state and reaction
  interfaces. System 181, PS-DVB, and other named systems should become
  regression fixtures/examples rather than core architecture.
- Force-field and QM choices should be explicit backend interfaces. Atom-type
  assignment, bonded-parameter resolution, charge calculation, and package
  writing remain separate concerns, and every accepted parameter retains
  versioned provenance with no silent overlay.
- Audits should use versioned schemas and atomic writes. Installation tests,
  small external-tool integration tests, and full benchmark snapshots should
  complement the existing unit suite.
- The current directory is not detected as a Git worktree. Before a large
  refactor, the maintained source should be placed under version control and a
  frozen baseline tag/commit plus benchmark artifact manifest should be made.

### 2026-09-08 correction: dry-membrane geometry input controls box height

- The validated xpoly dry-membrane protocol does not directly prescribe the
  final membrane thickness or final in-plane box dimensions. The user-facing
  geometric control should be the fixed z box height (`Lz`), equivalently the
  separation of the two z walls.
- `Lx` and `Ly` evolve during high-temperature/high-pressure annealing under
  xy pressure coupling. The final dense membrane thickness and in-plane area
  are measured properties of the relaxed result, not independent construction
  inputs.
- A separate user-facing `padding` option is not needed for the current
  protocol. Here `padding` would merely mean the empty gap between the membrane
  and a box boundary/wall; any such gap follows from the chosen `Lz` and the
  resulting membrane geometry and should be reported by QC.

### 2026-09-08 cleanup policy for non-crosslinked and crosslinked membranes

- The word `padding` should not be used as an independent construction value
  in this workflow. The effective membrane-wall stand-off is an outcome of the
  van der Waals wall potential (including wall atom type, sigma/epsilon and
  linearization settings), temperature, and the relaxed membrane geometry.
- Current implementation audit: the crosslinked product already enters
  `run_copolymer_cleanup()` after reaction topology and counterion insertion.
  The intentionally non-crosslinked branch returns after first-dry relaxation
  without an equivalent bond/angle/piercing recovery loop. The common
  uncrosslinked source of the crosslinked branch also proceeds from first-dry
  relaxation directly to the balanced selector without this full cleanup gate.
- The cleanup algorithm should be generalized as a chemistry-independent
  structure-recovery engine with stage profiles, rather than copied into an
  ordinary-polymer implementation. Proposed profiles are
  `non_crosslinked_final`, `pre_crosslink_source`, and
  `post_crosslink_product`.
- All profiles retain overlap, bond, angle, improper/orientation as applicable,
  piercing, out-of-box, and force checks. Connectivity expectations differ:
  the two uncrosslinked profiles retain the requested number of independent
  polymer chains, while a crosslinked final membrane must meet its audited
  network-connectivity target after excluding counterions.
- Recommended execution order is shared packing/topology/initial soft+EM and
  cleanup before first-dry production relaxation; the crosslinked branch then
  performs selector/reaction/topology/counterions and a second post-reaction
  cleanup because reaction application can create new local defects. Final
  annealing is followed by hard QC in both branches, with guided recovery if
  final QC fails.

### 2026-09-08 thickness input and capability consolidation

- The recently added capabilities must be documented and tested as orthogonal
  dimensions: ordered multiblock architecture, `ligpargen-full` force-field
  generation, and intentionally non-crosslinked chains/membranes. In current
  terminology `ordinary_polymer` means non-crosslinked; it does not imply a
  homopolymer, and it may use an ordered multiblock architecture.
- `ligpargen-full` currently supports ordinary/non-crosslinked polymers,
  including its ordered-multiblock overlapping-fragment path; it is not yet a
  full crosslinked-product backend. This scope must be explicit in the
  capability matrix and CLI validation.
- Membrane thickness is not currently a first-class target-system field. The
  validated PolyConf packing path obtains a default box of
  `34.643224 x 34.643224 x 12.0 nm` from the chain-source contract, while final
  selection checks thickness uniformity (`thickness_cv`). The earlier proposal
  to expose target slab thickness, target density, explicit xy dimensions, or
  independent padding is superseded.
- The supported user control should be z box height/wall separation. The final
  xy dimensions and actual dense-film thickness emerge from the high-pressure
  xy-coupled annealing and are measured by final QC. Effective membrane-wall
  stand-off is governed by the wall potential and relaxed structure, not by an
  independent padding input.

### 2026-09-08 pre-dynamics geometry gate is mandatory

- Both the intentionally non-crosslinked final membrane and the uncrosslinked
  source used for later crosslink selection require cleanup of packing defects.
  A large defect population can prevent GROMACS from starting or cause LINCS,
  extreme-force, or coordinate-instability failures.
- Parameter-complete topology generation must therefore be followed by initial
  LAMMPS soft relaxation, GROMACS EM, and the iterative bond/angle/piercing
  recovery gate before first-dry production annealing or crosslink selection.
  Soft overlap removal alone is insufficient because chain/ring piercing is a
  topological defect that ordinary MD is not expected to repair reliably.

### 2026-09-08 LigParGen-full RTP maturity assessment

- The strict LigParGen-full RTP path is engineering-mature for its validated
  non-crosslinked, single-CU scope: LigParGen/BOSS supplies atom/LJ and bonded
  terms; xpoly writes explicit numerical bond, angle, proper, and improper
  occurrences into RTP residues, including cross-residue `-ATOM`/`+ATOM`
  references; `all_dihedrals=0` prevents pdb2gmx lookup duplicates; and strict
  topology, 1-4, parameter-source, and serialized charge-closure gates are
  present.
- The ordered multi-CU/multiblock overlapping-fragment implementation exists,
  but it needs a permanent real-system regression set before receiving the
  same maturity label. The README still contains an obsolete one-CU-only scope
  statement and must be reconciled with the implementation and capability
  matrix.
- LigParGen-full does not currently cover crosslinked products. Its coherent
  source provenance also does not prove that every novel torsion is physically
  accurate; chemical coverage and the approximately 200-atom fragment limit
  remain explicit applicability gates.
- Focused LigParGen/PolyConf/ordinary-mode tests currently pass: 41 passed.

### 2026-09-08 consolidated implementation roadmap

- Preserve the current 292-test baseline and validated scientific artifacts
  before structural refactoring. Introduce a capability matrix whose separate
  axes are polymer architecture (`single_cru`, `ordered_multiblock`), reaction
  mode (`non_crosslinked`, supported crosslink strategies), force-field
  backend (`foyer_gromacs_oplsaa`, `ligpargen_full`), and geometry mode.
- Promote z box height/wall separation into the versioned target contract and
  propagate it through PolyConf source generation, packing, PDB/GRO boxes,
  wall MDPs, fingerprints, resume validation, and QC. Do not expose target xy,
  target density, target slab thickness, or independent padding in the current
  validated 2D protocol.
- Generalize cleanup into reusable stage profiles. Both the non-crosslinked
  final membrane and the pre-crosslink source must pass initial soft/EM and
  iterative geometry recovery before production annealing/selection. The
  reacted product retains its second post-reaction cleanup and stricter network
  connectivity gate.
- Connect adaptive multicycle energy search to the final non-crosslinked
  product. Crosslinked mode continues to run adaptive search only after the
  post-reaction cleanup and formal annealing; the intermediate first-dry source
  does not receive a second adaptive search.
- Reconcile and regression-test the LigParGen-full multiblock implementation,
  documentation, explicit RTP projection, cross-residue terms, 1-4 pairs, and
  serialized charge closure. Crosslinked LigParGen-full remains fail-closed.
- After contracts and behavior are protected, split `copolymer_input.py`,
  `dry2d_integrated.py`, and `cli.py`, and remove production imports from
  `system181_*` helpers. Standardize stage/audit schemas and add `--until`,
  `--from`, and fingerprint-safe `--resume` orchestration.

### 2026-09-09 implementation result

- Added a four-axis capability contract and a 24-row machine-readable matrix.
  `xpoly-mainline show-capabilities` prints it; unsupported LigParGen-full
  crosslinked products and crosslinked single-chain geometry fail closed.
- Added schema-v2 `TargetSystem.box_height_nm` with a 12 nm default. The value
  is part of the target fingerprint and is propagated through PolyConf source
  generation, packing, PDB/GRO box records, GROMACS wall placement,
  InterMol/LAMMPS z bounds, and cleanup/relaxation audits. Final xy area and
  membrane thickness remain measured outputs.
- Introduced one generic cleanup engine with stage-specific graph contracts.
  Packed structures are cleaned before first formal annealing; the relaxed
  crosslink precursor is checked/cleaned again before site selection; the
  ordinary final membrane is checked/cleaned before adaptive final annealing;
  reacted products retain the established post-crosslink cleanup.
- The intentionally non-crosslinked branch now performs adaptive multi-cycle
  annealing on its final product. The first cycle generates fresh 300 K
  velocities because an EM-only cleanup seed has no compatible MD checkpoint.
- Fixed the LigParGen-full ordered-multiblock maturity gap with a permanent
  real-system snapshot for the corrected-cap 9 x 16-CU plus 12-CU chain. The
  regression verifies 19 states, explicit intra/cross-residue terms, source
  isolation, charge closure, and the 38-fragment/200-atom overlap contract.
- Production selector/reaction code now imports `membrane_builder.py`, and
  chemistry loading uses `load_copolymer_specs()`. Historical system181 names
  remain only as compatibility aliases or reference-evidence labels.
- Split multiblock CLI normalization, ordinary final packaging, final ordinary
  annealing, cleanup profiles, and membrane construction into focused modules;
  removed more than 500 lines of unreachable hard-coded synthetic packing.
- Final full regression: 306 tests passed. Detailed records are in
  `refactor_completion_audit_20260909.json` and
  `docs/architecture_refactor_20260909.md`.

### 2026-09-09 crosslinked LigParGen-full + RESP backend

- The `ligpargen-full` capability is extended from ordinary polymers to the
  supported two-ended residue-replacement/specbond crosslinked mode. Ordinary
  CU states and the reacted two-branch-plus-linker neighborhood are sampled by
  expanding, overlapping LigParGen/BOSS fragments up to 200 atoms. Two stable
  overlap radii are required before an atom/LJ or bonded assignment is accepted.
- Foyer and stock GROMACS bonded parameters are not consumed by this backend.
  Intra-residue and cross-residue bonds, angles, proper torsions, and impropers
  are numerical RTP entries. Branch-linker interactions are exact LigParGen
  rows and are materialized after `pdb2gmx/specbond`. A pseudo-type mismatch may
  be resolved at the LigParGen bonded-class level only when every observed row
  has one parameter set; disagreement is a hard blocker.
- Crosslinked RTPs use `all_dihedrals=1`. This preserves the full explicit
  proper set during special-bond processing; lookup-only duplicates of an
  already explicit quartet are removed by the strict gate. Ordinary
  LigParGen-full RTP behavior remains unchanged.
- Constrained RESP replaces RTP charges only. Ordinary state totals are closed
  as before. Equivalent BRANCH states and XLINK are closed jointly so
  `2*q(BRANCH)+q(XLINK)` equals the declared crosslinked-product charge.
- The dry2d selector now excludes absolute chain-terminal CUs because START/END
  cap states are not interior BRANCH states. The LigParGen gate also handles
  repeated residue numbers produced by `pdb2gmx -merge all` and resolves the
  force-field directory from the current copied package, not a stale audit path.
- A real PE crosslinked smoke probe passed `pdb2gmx` and `grompp` with 2/2
  special bonds, zero missing parameters, zero RTP/topology mismatches, exact
  1-4 coverage, and no stock GROMACS bonded fallback.

### 2026-09-09 automatic first-shell RESP caps for LigParGen-full + RESP

- When `--force-field-backend ligpargen-full` and
  `--ligpargen-charge-source resp` are selected, omission of `--resp-cap` now
  activates automatic directional cap assignment. `--auto-resp-cap` exposes
  the same behavior explicitly. Any explicit user `--resp-cap` remains the
  authoritative override, including deliberately reduced-cost caps such as
  `[C[*]]`.
- Cap connectivity is inferred from the actual expanded chain architecture,
  not reconstructed from atom-type names. For each CU side, xpoly identifies
  every nonterminal neighboring CU and extracts the smallest sanitizable
  one-port subgraph that reproduces the neighbor attachment atom's element,
  charge, hybridization, aromaticity, bond orders, and heavy-atom first shell.
- Inference fails closed if one CU side is used next to chemically
  inequivalent first-shell environments. The user must then provide a
  directional cap or represent the contexts as distinct CU states; xpoly does
  not select one environment arbitrarily.
- The graph-derived cap is provisional until LigParGen/BOSS has parameterized
  the complete start/normal/end and reacted neighborhoods. Before RESP starts,
  xpoly checks the LigParGen atom projection for every source attachment atom
  used in cap inference. An untyped attachment blocks the automatic pipeline.
- Decisions, source neighbors, generated cap SMILES, graph signatures, and
  post-typing confirmation rows are stored in
  `automatic_resp_cap_assignment_audit.json`. Older packages without this file
  and packages with user caps remain backward compatible and do not enter the
  new confirmation gate.
- The 181 pyridinium input probe generated ten directional cap specifications,
  all resolving to `[CC[*:1],CC(C)[*:1]]`, and passed the first-shell design
  audit before the intentionally unexecuted LigParGen/RESP stages. The full
  regression suite passes with 326 tests. A separate PE probe ran the real
  local LigParGen/BOSS parameterization and then confirmed both inferred port
  environments against the resulting `CPL`/`CPR` atom projection; no QM/RESP
  calculation was launched for that integration probe.

### 2026-09-10 LigParGen bond-shell convergence and charge serialization

- The local-fragment `radius` has always represented shortest-path depth on
  the molecular bond graph, not Cartesian distance. The preferred CLI term is
  now `--ligpargen-bond-shell-depth`; the historical
  `--ligpargen-fragment-radius` spelling remains a compatible alias.
- The first full 181 pyridinium run exposed a real boundary effect for the
  `CU1_BRANCH:N11-XLINK:CX1-CX2-OX2` proper. At bond-shell depth three, the
  cut fell beyond `OX2` and H-capping made BOSS classify it as hydroxyl `OH`,
  yielding `(16.736, -16.736, 0, 0, 0, 0)`. At depths four and five the ether
  neighbor was retained, BOSS assigned `OS`, and both models returned
  `(0.628, 1.883, 0, -2.510, 0, 0)`. Only the latter converged assignment was
  accepted.
- Local-model cut ordering is deterministic and RDKit embedding now uses
  multiple deterministic ETKDG attempts plus a deterministic random-coordinate
  fallback. If whole-state overlap still differs only in parameter values,
  xpoly can validate each disputed interaction with smaller interaction-centered
  bond-shell models; interaction-set or atom/LJ disagreement remains blocking.
- GROMACS six-decimal charge serialization now closes a residue using multiple
  equal-charge groups when one group cannot absorb the residual. If exact group
  equality and integer charge are arithmetically incompatible at fixed precision,
  only the final microcharge unit is split, the unquantized equality remains
  unchanged, and the exception is explicit in the charge-closure audit.
- The real system181 LigParGen/BOSS package rerun passed with 21 states, 399
  projected atoms, 2688 bonded interactions, and 320 special-bond interactions.
  The generated package is marked `success=True` and `production_ready=True`.
  Automatic RESP-cap post-typing confirmation now follows the CU index and
  original local atom token rather than assuming every renamed RTP port is
  literally `CPL/CPR`; the real 181 package confirmed all 20 attachments.
  The full test suite passes with 331 tests when run with the installation's
  required `PYTHONNOUSERSITE=1` isolation.

### 2026-09-22 crosslinker endpoint-axis placement and deferred bonded repair

- Endpoint-constrained RDKit/UFF placement no longer rejects a crosslinker only
  because its largest internal bond exceeds 2.0 A. Finite residual distortions
  from 2.0 through 4.0 A are marked `bonded_cleanup_required` and proceed through
  topology generation, local bonded repair, LAMMPS soft minimization,
  `nve/limit`, final minimization, and bond QC. Values above 4.0 A remain a hard
  failure rather than being handed to dynamics.
- After endpoint fitting, the complete crosslinker is rotated rigidly around
  its fixed endpoint-to-endpoint axis. A deterministic 10-degree coarse scan
  followed by a 1-degree local scan first minimizes z-boundary violations and
  then severe direct-space overlaps. This operation preserves both endpoint
  coordinates and every internal distance/bond order.
- The raw-build audit now records the selected angle, z overflow, endpoint
  displacement, severe-overlap count,
  `crosslinker_bonded_cleanup_required_count`, and
  `crosslinker_z_bounds_failure_count`. A nonzero z failure means no tested
  rigid axial orientation could fit the linker inside the requested margin;
  it is not silently reported as a successful orientation.
- Local bonded repair now triggers above 2.0 A so the deferred range is
  consistent with the placement audit. The existing serial LAMMPS soft cleanup
  retains harmonic bonded terms, uses the enlarged communication cutoff, and
  remains the main relaxation stage for crosslinked cycles.
- CPU-only validation passed all 398 tests with `CUDA_VISIBLE_DEVICES` empty
  and `PYTHONNOUSERSITE=1`; no GPU calculation was launched.

### 2026-09-22 exact MILP fallback for topology-uniform crosslink selection

- The stochastic same-chain-pair endpoint-swap refinement can become trapped
  even when all topology constraints are jointly feasible. The 10 nm/10-chain/
  120-crosslink 181 case selected all 120 links and reached exact global branch
  counts, but stopped with one per-chain branch-index lower-bound violation
  after 300,000 local trials.
- A deterministic sparse binary MILP fallback now uses SciPy/HiGHS, already a
  required xpoly dependency. Candidate edges are binary variables and endpoint
  occupancy is represented explicitly. Hard linear constraints cover the exact
  crosslink count, endpoint uniqueness, per-chain endpoint totals, global and
  per-chain branch quotas, sequence-bin limits, minimum endpoint spacing, and
  every sliding window implied by the maximum-unlinked-run gate.
- The first MILP stage preserves every chain-pair count from the mature selector.
  Only if that subspace is infeasible does a second stage allow chain-pair
  redistribution while retaining `max_pair_count`, minimum pair coverage, and
  minimum partner degree. Both stages are rechecked with the existing selector
  QC rather than trusted solely from solver status.
- A CPU-only replay of the real 10 nm candidate graph used 44,000 edge variables,
  1,200 endpoint variables, 4,723 constraints, and 200,280 sparse matrix
  nonzeros. HiGHS proved an optimal fixed-pair-count solution in 76.75 s using
  at most 520 MB RSS. It retained 103 of 120 original links and passed with
  pair coverage 44, minimum partner degree 8, exact global branch counts of 30
  for indices 1-8, per-chain branch counts of 2-4, minimum sequence spacing 3,
  and maximum unlinked run 12.
- This result establishes that the historical 10 nm failure was a local-search
  limitation, not a contradiction among the requested topology constraints.
  Full CPU-only regression passes with 400 tests; no GPU work was launched.

### 2026-09-22 canonical RTP names in membrane reaction construction

- The first post-MILP 6 nm replay exposed an interface mismatch rather than a
  chemistry or selector failure. The CU-state typing projection called the
  reactive nitrogen `CU2_BRANCH:N21`, while overlapping LigParGen-full
  parameterization correctly canonicalized the same atom to `B02:N12` so it
  matched the NORMAL state and generated specbond rule. The force-field RTP
  therefore contained `N12`, but the structure builder still tried to create
  the pre-canonical `N21`, leaving no branch coordinate under `(chain, CU)`.
- Membrane and reaction-template builders now overlay
  `crosslinked_atom_projection.csv` on the earlier CU-state projection before
  constructing coordinates. The final RTP namespace is the single authority;
  conflicting canonical mappings are a hard error.
- A real 6-chain, 72-crosslink replay passed the former `(3, 22)` failure and
  generated a 19,416-atom raw crosslinked structure. Three focused tests and
  the full isolated CPU suite pass; the latter is now 403 tests.
- That replay also revealed a separate unresolved box-contract defect. The
  requested 6.0 nm initial z box expanded during cleanup/relaxation to about
  8.6 nm, and subsequent z-reference reimaging produced a 10.1 nm coordinate
  span. Eight of 72 inserted linkers consequently retained z-boundary
  violations after endpoint-axis rotation. Fixed wall separation and z-image
  canonicalization must be corrected before interpreting the height sweep as a
  controlled 6-20 nm comparison.
## 2026-09-22: dry2d 目标盒高改为不可变物理墙间距

### 问题

6--20 nm 高度扫描暴露出旧流程混用了三种不同概念：用户要求的膜盒高、
LAMMPS 为容纳当前原子而临时生成的 z 数据边界、以及可视化/重成像后的原子
跨度。旧的 `adjust_lammps_z_bounds_strict()` 和 `_restore_box_floor()` 会按原子
跨度增加 z 盒长；交联前 `_write_z_reference_reimaged_gro()` 还会逐原子选择
最近 z image。真实 6 nm 案例因此依次变为约 8.43 nm，并在交联前产生约
10.11 nm 的直接 z 跨度，使不同初始盒高不再可比较。

### 修改

- 新增 `xpoly_mainline/fixed_z_box.py`，统一实现固定 z 盒契约。
- `TargetSystem.box_height_nm` 在 dry2d 中定义为 `z=0` 与
  `z=box_height_nm` 两个物理墙面的不可变间距。
- 固定盒流程只允许对整个结构施加一次全局 z 平移；禁止逐原子或逐连通分量
  进行 z 周期重成像。
- 如果直接非周期 z 跨度超过目标高度，立即以
  `target_box_infeasible` 失败，不再静默扩盒。
- 初始刚性 PolyConf 链装箱自动保留 0.25 nm 墙安全层；该值来自当前
  LAMMPS `wall/lj126` 的 2.5 A cutoff，不是新增的用户 padding 参数。
- InterMol 转换后的 LAMMPS data 强制使用 `0..target_height` 的 z 边界；
  LAMMPS 边界改为 `p p f`，墙固定在目标边界，xy-NPT 只改变 x/y。
- cleanup 的常规、fallback 和 residual LAMMPS 路径均继承同一固定盒契约。
- 固定盒 dry2d 的全部 GROMACS EM 使用 `pbc=xy`、双 z 墙和 3dc Ewald；
  不再在 cleanup 中临时退回 `pbc=xyz`。
- cleanup 审计记录策略版本 `dry2d_fixed_physical_z_v1`、目标高度、输入/输出
  盒、直接 z 跨度和是否保持高度；旧策略的 first-relaxation 结果不能被复用。
- bulk3d 与未显式传入目标高度的兼容调用继续保留原行为。

### 验证

- 全测试：`406 passed`。
- 真实 181、6 条 x 150 CU、6.0 nm 装箱：保留 0.25 nm 墙安全层后成功，
  `z=0.251..5.731 nm`，最小链间距 `0.25087 nm`。
- InterMol/LAMMPS CPU 冒烟：15,312 atoms，z data box `0..60 A`，
  `boundary p p f`；两次最小化和 10-step xy-NPT 完成，
  `Dangerous builds=0`。
- LAMMPS 回写：盒高 `6.000 nm`，原子 `z=0.264..5.736 nm`。
- 旧 6 nm 流程的 8.428 nm 与 10.112 nm 跨度结构现在均被明确拒绝为
  `target_box_infeasible`。
## 2026-09-22: 将拓扑均匀性约束推广到周期性 3D 体相

`bulk3d-build` 原先已经采用 xyz 周期最小镜像距离，并检查每条链的端点数、
链对覆盖、连接伙伴数和单一链对交联数，但没有继承 dry2d selector 后来增加的
两类拓扑约束。现在 3D selector 会复用同一套端点交换 + binary MILP 求解器，
并增加以下硬门槛：

- eligible branch index 的全局精确配额与逐链容差；
- 同一条链上已选端点的最小序列间隔；
- 每链 sequence-bin 上限；
- 每条链的最大连续未交联区段（不可达时采用理论最小上限）。

这些约束只依赖聚合物图、链编号和 CU 序列，不依赖二维或三维几何，因此可在
GPU 空闲前完成并验证。3D 交联中心和端点分箱指标仍会参与初始候选排序并写入
审计，但不再与拓扑指标混成 selector 硬门槛。最终经历 cleanup/annealing 后的
`bulk3d_qc` 仍严格同时检查拓扑门槛、交联中心 3D CV 和聚合物原子 3D 密度 CV。
因此职责分为：selector 保证网络拓扑，最终 QC 判断真实松弛体相是否空间均匀。

回归验证：`python -m pytest -q`，406 passed。

## 2026-09-22: fixed-z GPU 冒烟验证与开发优先级切换

在 GPU4PySCF 仅低负载占用显卡期间，对修复后的 fixed-z dry2d 路径进行了短程
GROMACS GPU 实测。测试体系为 pyridine 181、6 条 150-CU 链、目标盒高
6.0 nm，共 15,312 atoms。结果如下：

- LAMMPS cleanup 回写盒高：`6.00000 nm`；
- GPU L-BFGS EM 收敛到 `Fmax=90.924149 kJ mol^-1 nm^-1`，盒高仍为
  `6.00000 nm`；
- 1 ps 半各向同性 NPT 冒烟测试将 PP 和 PME 同时映射到 GPU；
- xy 盒边由 `34.64358 nm` 变为 `34.62959 nm`，z 盒边严格保持
  `6.00000 nm`；
- NPT 末态原子 z 范围为 `0.327..5.658 nm`，没有越过物理墙；
- 未出现 fatal、NaN、bond missing 或墙/盒契约错误。

该结果证明 fixed-z 修复至少在 LAMMPS cleanup、GPU GROMACS EM 和短程
xy-NPT 路径上有效，并与旧流程从 6.0 nm 漂移到 8.427 nm 的结果形成直接
对照。完整 11 ns first-dry annealing 和最终多轮退火仍属于二维制膜的正式
生产验证，不能由本次 1 ps 冒烟测试替代。

根据当前项目安排，开发与生产测试优先级暂时切换到三维体相模型。二维制膜
任务及其完整长程 fixed-z 验收保留为明确待办，不删除、不回退，也不复用旧的
盒高漂移结果。三维体相模型继续采用已实现的 xyz 周期候选搜索、拓扑均匀性
硬约束、3D 空间均匀性最终 QC、cleanup 和自适应多轮退火流程。

## 2026-09-25: CrossParGen 记录迁移与近期主线修改补记

本文件从 `xpoly_mainline_20260921/Discussion_on_modification.md` 完整迁入
CrossParGen 主仓库。后续凡涉及架构、物理模型、参数来源、生产流程、恢复策略
或验收门槛的实质修改，均继续在本文件追加简明记录；Git commit、README 和
专项审计文件仍作为更精确的代码与运行证据。

自 2026-09-22 以来已经落地的主要修改如下：

- 项目对外名称改为 CrossParGen，同时保留必要的 xpoly 兼容入口；作者、课题组
  归属和 BOSS 5.1 第三方许可边界写入仓库文档。
- 建立 portable chemistry package，使完成参数化和 coverage/topology gate 的
  体系可以一次打包，随后跨机器重复构建 dry2d 或 bulk3d；盒子尺寸从可移植
  单链化学来源中解耦，避免旧 bulk3d `source.json` 的盒长静默污染新 dry2d
  任务（commit `085925f`）。
- 将历史 `pe_cc_smoke` cleanup runtime 纳入仓库部署，不再依赖用户主目录外部
  文件（commits `d838fed`, `ecebeaa`）。
- 修复多 rank LAMMPS CPU affinity：每个 MPI rank 绑定外层 cpuset 中不同的
  物理核心，清除仅限 LAMMPS 子进程的 `OMP_PROC_BIND`/`OMP_PLACES`，并写入
  运行时 affinity audit；正式路径、bulk3d 和实验 helper 共用同一实现
  （commits `52ba46a`, `ed14747`）。
- 顶层增加并贯通独立的 `--gromacs-ntomp` 和 `--lammps-ranks`，不再让正式
  cleanup/annealing 路径内部固定使用 8 核；请求资源超过当前 affinity 集合时
  fail closed（commit `873ec7f`）。
- dry2d selector plan 在一次 candidate 中只生成一次，并经 source/config/seed/
  implementation/output provenance 后传给全原子构建；局部拓扑细化停滞时提前
  切换到硬约束 MILP，避免 system361 空转 300000 次（commit `1d481e4`）。

同日重新审查 dry2d 墙面与 Cl- 生命周期后，确认两个原先混在一起的问题：

1. Cl- 曾在整个 `0..box_z` 区间采样，可能落到距墙仅 0.01--0.05 A 的位置，
   `wall/lj126` 力随 `r -> 0` 发散，能够在第一个动力学步造成 Lost atoms；
2. `wall/lj126` 的 2.5 A cutoff 是势能作用范围，不是必须完全排空的安全层。
   将所有距墙小于 2.5 A 的共价原子判为失败，会错误拒绝正常处于墙势作用区的
   结构。

据此采用以下明确分工（local commit `aef7c6f`）：

- 共价网络先完成最终 z 居中，然后在 `[2.5 A, box_z-2.5 A]` 内插入 Cl-；
- 含 Cl- 的结构进入 cleanup 后冻结 z 坐标基准，prepare、LAMMPS 输出收集和
  fixed-z box restore 均不再进行整体 z 平移；
- 2.5 A 保留为当前墙势 interaction cutoff 和保守的 Cl- placement margin；
- 1.0 A 作为 LAMMPS 前的硬 wall-singularity guard，极端贴墙原子继续 fail
  closed；1.0--2.5 A 内的原子被审计但不因进入作用层而自动失败；
- 最终 InterMol/LAMMPS 消费的 GRO 和 topology SHA256 被写入 prepare audit；
- counterion policy 升级为 v2，旧 v1 坐标缓存不能被静默复用。

交联剂的墙面取向问题仍需独立重视。当前代码已经实现
`_orient_crosslinker_about_endpoint_axis()`：固定两个反应端点，以端点连线为轴
做 10 degree 粗搜索和 1 degree 精搜索，在不改变端点及内部几何的前提下优先
减少 z 越界和严重碰撞，当前 placement margin 为 1.5 A。四套体系出现约
1.51--1.84 A 的 XLK 最小墙距，说明该算法正在生效，而不是缺少轴向旋转。

后续增强方向是把轴向旋转从“放置与审计”提升为 selector 的几何可行性反馈：
若任何轴向角度都不能满足 placement margin，则将该候选交联边标记为不可行并
让 selector/MILP 更换端点；pdb2gmx 重建氢后还需再次验证完整 XLK 包络。不能
通过任意缩小 wall cutoff 来掩盖不可行交联几何。cutoff 可以由 CrossParGen 在
生成 LAMMPS 输入前按 wall sigma 和选定物理模型计算，但同一组厚度/组成对比应
使用一致的墙模型和参数。标准 `fix wall/lj126` 可让墙位置、epsilon 和 sigma
使用 equal-style variable；cutoff 本身按固定距离参数处理，如需阶段间改变，应
拆分 run 并重新定义 fix，而不是在单段轨迹中随坐标自适应。

本轮完整回归结果：`496 passed, 8 skipped`。没有为验证代码而启动正式制膜
生产任务。旧 run-dir 可复用已通过的 11 ns first-dry annealing、pre-crosslink
cleanup 和 selector plan；重新运行时保留 `--execute-topology`，由 v2 流程重建
counterion 状态及后续失败阶段。

## 2026-09-25: 考虑将临时 LAMMPS 墙改为纯排斥截断

讨论确认，LAMMPS soft cleanup 只是进入正式 GROMACS 长程退火前的几何预处理：
它负责消除原子重叠、缓释局部应力并维持固定 z 边界，不负责决定最终平衡膜的
密度分布。因此当前 `wall/lj126` 在 `sigma=1.0 A`、`cutoff=2.5 A` 下包含的
约 `1.122--2.5 A` 吸引尾部并非必需，而且可能在预处理阶段引入不希望的墙面
富集倾向。

候选修改是保持 `epsilon` 和 `sigma` 不变，将 cutoff 设为 LJ 势能最低点：

```text
rc = 2^(1/6) * sigma = 1.122462... A  (sigma = 1.0 A)
```

LAMMPS 会将 wall 势能在 cutoff 处平移到零；选择势能最低点作为 cutoff 时，
截断处的解析力也为零，因此得到近似 WCA 的纯排斥墙。该修改不能与现有三个
距离概念混用，正式实现前应拆分并分别命名：

- LAMMPS wall interaction cutoff：候选值 `1.122462 A`；
- Cl- placement margin：可暂时保留保守的 `2.5 A`，之后单独验证是否缩小；
- hard wall-singularity guard：继续使用 `1.0 A`，除非力阈值验证支持调整；
- XLK endpoint-axis placement margin：当前为 `1.5 A`。

目前只记录为待验证设计，不立即替换生产参数。最小验收应包括：生成的 LAMMPS
输入参数审计；在 cutoff 内外的势能/力连续性检查；四套 pyridine dry2d 固定
坐标 preflight；短程 LAMMPS soft CPU 实测无 Lost atoms/NaN；与旧 2.5 A 墙的
墙附近 z-density、最大力和 cleanup 后几何对照；以及后续 GROMACS fixed-z EM
与退火入口兼容性。最终平衡结构仍由正式 GROMACS 长程、多轮退火和最终 QC
决定，不能用 LAMMPS soft 阶段结果替代。

### 关于进一步减小 wall sigma 的讨论

技术上可以减小 `wall/lj126` 的 sigma；若继续采用纯排斥截断，则
`rc = 2^(1/6) * sigma` 也会按比例缩小。但 sigma 控制的是墙势的长度尺度和
排斥核心，不等同于几何越界阈值。当前 XLK placement margin、Cl- placement
margin 和 hard singularity guard 是独立策略；只改变 sigma 不会自动改变这些
判定，机械地将所有阈值一起缩小则可能只是放行危险坐标。

在固定 epsilon 下减小 sigma 还会使墙力在更靠近墙的位置才开始显著增大，形成
更窄、更陡的排斥区。对于 1000 K、1 fs 的 LAMMPS soft 动力学，这可能增加原子
单步进入高力区甚至越过墙面的数值风险，因此不能仅以“减少预检违规数”为目标
选择 sigma。后续如测试 sigma，应至少比较 `1.0`, `0.9`, `0.8 A` 三档，并使
cutoff 按 WCA 关系联动；验收指标包括最大墙力、最小墙距、Lost atoms、时间步
稳定性、墙附近密度和转入 GROMACS 后的初始最大力。最终 sigma 应由预期的有效
排斥距离和数值稳定性共同确定，而不是按当前结构的最小 z 距离追随调整。

## 2026-09-25: WCA 墙与交联剂轴向放置正式实现

经讨论确认保持 `wall/lj126` 的 `sigma=1.0 A` 和
`epsilon=1.0 kcal/mol`，但将临时 LAMMPS cleanup 墙的 cutoff 改为
`2^(1/6)*sigma=1.122462 A`。该点是 LJ 力为零的位置，截断后只保留靠墙侧的
排斥力，不再保留原 `1.122--2.5 A` 的吸引尾部。正式 GROMACS 长程退火和其
边界设置本轮不修改。

实现中将原来混用的距离拆分为四个独立策略：LAMMPS 墙 interaction cutoff
为 `1.122462 A`；Cl- placement margin 与初始刚性链装箱 margin 继续为
`2.5 A`；XLK endpoint-axis placement margin 为 `1.5 A`；LAMMPS 前的硬
wall-singularity guard 为 `1.0 A`。旧的 `DRY2D_WALL_CUTOFF_NM` 只作为外部
兼容别名保留，并明确指向真实 interaction cutoff，内部流程全部改用语义明确
的常量。墙模型和版本写入 prepare、LAMMPS、cleanup 与 counterion provenance，
旧的 2.5 A 墙缓存不能静默复用。

交联剂几何预处理继续固定两个反应端点，以端点连线为轴作 10 degree 粗搜索和
1 degree 精搜索。selector 在调用局部搜索/MILP 前，先按两端 attachment 距离
求共同方向分量的可行区间，剔除数学上不可能让两个 XLK 端点同时满足 1.5 A
margin 的候选边；这属于同一次 selector invocation。随后新增端点目标方向的
wall-first 排序：先最小化两个 XLK 端点
对 1.5 A margin 的越界，再优化与其他 branch 位点的碰撞距离；随后轴向旋转
优化完整 XLK 包络。任何无法满足 margin 的 XLK 现在会使 raw all-atom build
明确失败，不能进入 topology 或 LAMMPS。`pdb2gmx` 补氢并完成最终共价网络
居中后，还会在插入 Cl- 前再次检查所有 XLK 原子的 1.5 A margin。

“冻结 z 坐标基准”仅表示插入 Cl- 之后禁止 cleanup wrapper 再对整个体系施加
额外的刚体 z 平移，以保证 counterion audit 与最终 InterMol/LAMMPS 消费坐标
一致；它不冻结任何原子的 z 自由度。Cl-、聚合物和交联剂在 LAMMPS soft 与
后续 GROMACS 动力学中仍可正常运动，只受非周期 z 边界和墙势约束。

为保留旧 run-dir 中昂贵的 first-dry 退火、pre-crosslink cleanup 和 selector
结果，恢复流程不会复用缺少当前 wall/config/hash provenance 的旧 Cl- 坐标；若
GRO 与 topology 中旧 Cl- 数量严格一致，则先从二者剥离该自由离子群，重新居中
未改变的共价网络，再用相同 seed 和新策略确定性重插。旧墙模型下已经 terminal
完成的 candidate 也不会被当前 wall-model version 静默当作本轮完成结果。

## 2026-09-25: GROMACS 墙 atomtype 生命周期修复

四套真实 dry2d 恢复运行证明上一轮 LAMMPS WCA 墙、Cl- 生命周期和 XLK 轴向
放置修改有效：post-crosslink wall preflight 与 12-rank LAMMPS 均通过，且没有
Lost atoms、Bond atoms missing 或非数值错误。新的共同失败发生在后续
GROMACS L-BFGS/steep 的 `grompp`：MDP 指定 `wall-atomtype = W W`，但
post-crosslink cleanup staging 丢失了运行期墙类型定义。

精确根因是旧 `_ensure_wall_atomtype_overlay()` 只属于
`dry2d_integrated.py` 的早期私有路径；通用 `stage_topology_workspace()` 对新建的
交联后拓扑仅做文件 staging，没有重新 provision 墙类型。因此 first-dry 和
pre-crosslink 拓扑有 `W`，post-crosslink 新拓扑却没有。

现将该逻辑提升为独立的 `crosspargen.gromacs_wall` 合同。新运行文件统一命名为
`crosspargen_wall_atomtypes.itp`；旧 `xpoly_wall_atomtypes.itp` 只作为恢复兼容
输入识别并迁移。合同保证 include 位于 `forcefield.itp` 之后、第一个
`[ moleculetype ]` 之前，递归解析 include，并要求 `W` 恰好定义一次。缺失、
重复或参数冲突均 fail closed。cleanup staging 在昂贵 LAMMPS 前 provision 和
预检；L-BFGS、steep、正式退火及 adaptive annealing 在每次 `grompp` 前复检
实际 MDP 与 topology，并记录文件哈希、helper 哈希和解析结果。

GROMACS 墙参数保持既有运行值 `sigma=0.3190 nm`、
`epsilon=0.6500 kJ/mol`，语义是 `wall-type=12-6` 的非分子伪原子类型；没有把
LAMMPS cleanup 的 `sigma=1.0 A`、`epsilon=1.0 kcal/mol` 或 WCA cutoff
复制到 GROMACS。真实 GROMACS 2024.5 最小夹具中，steep 和 L-BFGS 两种带墙
MDP 均成功通过 `grompp` 并生成 TPR。

恢复时，GROMACS-only 墙 include 不参与 LAMMPS 分子拓扑语义哈希。若旧
post-crosslink LAMMPS 的 GRO、运行参数和去除墙 include 后的拓扑语义均一致，
可以复用其成功输出，仅重建 GROMACS topology staging 并从 final L-BFGS/steep
继续；不需要重算 first-dry 11 ns、selector、交联构建或已通过的 LAMMPS。

## 2026-09-26: dry2d 完整命令自动断点恢复

真实 system091 恢复测试暴露出阶段控制语义错误：完整生产命令中的
`--execute-cleanup` 和 `--execute-formal-annealing` 本应表示最终必须完成这些
阶段，但旧代码把 `execute=True` 当成“强制重新执行”。因此已经 accepted 的
first-dry 11 ns 仍进入分段退火；新版墙 overlay 引起的 MDP/topology 字节变化又
触发 `annealing_restart_provenance_changed`，把旧 checkpoint 和终态 GRO 移到
stale 文件后从 step 0 重算。

本轮增加 `crosspargen.dry2d_resume`，在任何科学产物搬移、覆盖或昂贵 MD 之前
扫描 run-dir 并写出 `resume_plan.json`。恢复被建模为阶段依赖图，每阶段记录
`valid`, `migrated_valid`, `resumable`, `stale`, `missing` 或
`not_requested`、字节/语义哈希、checkpoint 证据、失效传播和自动选择的恢复
边界。target fingerprint 不一致时在旧文件发生变化前 fail closed。

已完成 first-dry 以终态 post-EM GRO、原子顺序、盒子/PBC、输入 PDB、accepted
QC、展开后的 topology 语义、MDP 物理语义和墙合同为复用依据，不再要求保留
checkpoint。MDP 注释/格式变化以及旧 `xpoly_wall_atomtypes.itp` 到
`crosspargen_wall_atomtypes.itp` 的等价迁移不会使 11 ns 结果失效；时间步、
步数、温度、墙参数、盒子、原子顺序或分子 topology 的真实变化仍会失效。
未完成退火只有在坐标/状态字节严格一致且 MDP/topology 字节或语义兼容时才续跑。

装箱复用现在验证链数、DP、固定 packing candidate、随机种子、源链哈希、盒子、
PBC、算法版本和输出哈希。post-crosslink 路径继续复用语义兼容的 LAMMPS 输出
和重新 QC 后的 pre-EM 几何，从 L-BFGS/steep 继续；已经完整通过的 formal 11 ns
在完整命令下也会复用，避免 adaptive 阶段恢复时重复正式退火。正常生产只需
重复原始完整命令，`--skip-first-relaxation` 仅保留给调试和旧接口兼容。

恢复计划接受后，selector 后的全原子 raw build 还会核对 selector plan 指纹、
target fingerprint、chains/DP/crosslinks/candidate、geometry mode 以及 PDB/两个 CSV
产物哈希；pdb2gmx topology gate 则核对 raw PDB、坐标、topology 的字节或展开语义
哈希、PBC 和零缺参结论。两者有效时，即使完整命令仍含 `--execute-topology` 也不
重复执行。已有 run-dir 的 chemistry staging 与 runtime audit 写入也延后到
`resume_plan.json` 被接受之后；target 不兼容时只写独立 blocked audit，不覆盖
原 completion audit。

## 2026-09-26: pdb2gmx topology bundle 完整发布与旧目录迁移

四套 dry2d 原目录在自动恢复到 `pre_em_geometry_repair` 后共同被 GROMACS wall
contract 拦截。墙类型 `W` 已存在且唯一；真实缺失项是顶层 `topol.top` 在
`#ifdef POSRES` 中引用的 `posre.itp`。该文件仍留在
`pdb2gmx_probe_current_resp`，但旧 topology gate 只把 `topol.top` 和
`conf.gro` 复制到 `crosslinked_full_2d_raw`。后续 cleanup staging 又只扫描源目录
顶层的 `*.itp` 与 `*.ff`，所以无法恢复已经在上游发布时丢失的依赖。递归 wall
预检正确地暴露了这个不完整 bundle，不能通过忽略未启用宏分支来绕过。

本轮增加版本化的 `crosspargen_gromacs_topology_bundle_v1` 合同。topology gate
成功后递归解析本地 include closure，将顶层 topology、`posre.itp` 及其嵌套依赖
按原相对路径发布为普通文件，并记录逐文件 SHA256、来源、目标和 aggregate bundle
hash。cleanup 工作区不再使用顶层通配与指向上游的符号链接，而是根据实际闭包
重新物化独立副本。相对路径穿越被拒绝；逃出 bundle 根目录的符号链接只有在真实
目标位于显式受管理的 force-field resolver root 时才允许，且目标内容仍被复制为
普通文件，后续 wall 注入不会修改上游产物。bulk3d 使用相同的完整性合同，但不会
因此注入 dry2d 墙类型。

旧 run-dir 的 `resume_plan.json` 只做非破坏性评估。若发布 topology 缺少依赖，
只有 topology-gate audit 指向的 probe 顶层 topology 仍存在、其 SHA256 与既有
provenance 完全一致、且 probe 自身闭包完整时，阶段才标记为 `migrated_valid`。
计划被接受后，正式 topology reuse 才从该受信任 probe 恢复完整本地闭包并写出
`topology_bundle_resume_migration_audit.json`。来源缺失、哈希变化、闭包不完整或
路径不安全时，topology gate 标记为 stale，由阶段依赖图自动从该边界重建；不会
搜索任意同名 `posre.itp`，也不会要求用户增加 `--skip-*`/`--resume-from-*`。

## 2026-09-26: 子阶段续跑合同与 pre-EM 候选重新验证

真实旧 run-dir 表明 planner 与 executor 曾使用不同粒度：planner 根据
`make_dry_precleanup_audit.json` 判定20万步 LAMMPS 已完成，executor 却因为外层
`cleanup_profile_audit.json` 尚未 accepted 而重新进入整个 cleanup。与此同时，旧
counterion audit 仅缺新 lineage 字段、且 topology 只发生 GROMACS-only 发布迁移，
运行时仍剥离并重插 Cl-，改变 GRO 哈希并连锁使 LAMMPS 缓存失效。

本轮将阶段状态映射为明确 action：`reuse`、`migrate_then_reuse`、
`run_fresh_pre_em_qc`、`resume_next_iteration`、`rerun` 或 `blocked`。执行器消费已接受
计划中的 action，并与 planner 共用 counterion/LAMMPS validator；若运行时结论与
计划不一致则 fail closed，不再静默回退到昂贵上游阶段。已完成 LAMMPS 的物理身份
由输入 GRO、去除 GROMACS wall/POSRES/ion staging 后的分子 topology 语义、步数、
盒高和墙模型决定。MPI ranks、GPU id、CPU affinity 与 GPU/CPU fallback 路径仍完整
记录，但不使成功结果失效。

Counterion 迁移只允许在输出 GRO/TOP 哈希、数量、电中性、配置、seed、PBC、墙距和
策略均通过，且当前共价 topology 与旧输出具有相同 LAMMPS 物理语义时补写 lineage。
迁移不改动 GRO/TOP 字节。坐标、数量、seed、配置、墙策略或共价网络任一真实变化
仍必须重建。

旧 `cleanup_loop_audit.json` 中的 `cleanup_pre_em_box_restored.gro` 不直接升级为
accepted checkpoint。它先被标记为 `migrated_pending_validation`，并要求路径受限于
原 workdir、被旧 pre-EM/GROMACS 输入链明确引用。执行阶段用当前代码重新检查 bond、
angle、piercing、wall、原子/拓扑组成、counterion、盒高和交联连通性；通过后才写
`pre_em_geometry_repair_audit.json`。不通过时从该候选进入下一轮局部修复，而不是重跑
最初20万步 LAMMPS。

局部修复按轮写入 `geometry_repair/iteration_NNN/`。输入、输出、topology、物理语义、
完整 QC、前序 checkpoint id 和运行资源分别记录，最后原子写入 `completed_audit.json`
与 `latest_valid_checkpoint.json`。中断轮次没有 completed 标记，不会覆盖上一完整轮；
恢复从最后完整且物理上下文兼容的输出继续。

真实四套旧目录还暴露出一个更窄的边界问题：后续 counterion/topology 生命周期已经
改变当前发布的 `conf.gro` 字节，但旧循环修复产物仍有受信任的路径和 SHA256 证据。
若 LAMMPS 复用唯一失败项是 `source_gro_byte_identical`，且存在该下游候选或兼容的
事务 checkpoint，planner 现在把 LAMMPS 标记为
`superseded_pending_validation`，action 为 `validate_downstream_checkpoint`，并把恢复
边界推进到 `pre_em_geometry_repair`。executor 在任何正式 LAMMPS 启动前重新执行完整
QC；通过则直接进入 GROMACS，不通过则从候选继续局部修复。topology 语义、墙模型、
盒高、步数、engine health 或输出完整性任一不匹配时不适用这个例外。

## 2026-09-27: 旧几何检查点与原子索引键图强绑定

四套旧 dry2d 目录再次恢复时，旧 `cleanup_pre_em_box_restored.gro` 被当前重新生成的
交联 topology 解释，fresh QC 因而报告数百条异常长交联键并启动不必要的局部 LAMMPS
修复。键长检查本身始终使用最小镜像距离；错误发生在检查之前：旧坐标和新 topology
具有相同原子数，却不具有相同的原子索引—键连接关系。

根因是 `make_dry_style_cleanup/topol.top` 属于可变 staging 文件。旧 wrapper audit
记录的 topology 已被后续运行覆盖，而 resume validator 曾允许“当前 staging topology
与当前发布 topology 语义相同”替旧坐标证明身份。这样会把不属于当前键图的旧 LAMMPS
坐标误判为可重新验证候选。

恢复合同现在额外比较全局 atom-index bond graph。旧局部修复候选必须同时满足：候选
GRO 与旧 QC 输入逐字节一致、相邻 `soft_min.lammps-data` 可解析、该 LAMMPS data 的
原子数/键数/规范化键对 SHA256 与当前 GROMACS topology 完全一致。可变 staging
topology 只有在其文件 SHA256 等于旧 audit 记录值时才能参与旧结果认证。任何不匹配
在 fresh geometry QC 之前 fail closed，不会再把拓扑错配伪装成几何坏键。

新版事务几何 checkpoint 同时保存独立 topology 副本的文件哈希、LAMMPS 物理语义和
键图身份；恢复时重新计算三者，旧版本 checkpoint 或被修改的 topology 副本均不复用。
正式 LAMMPS 输出发布时也记录 GROMACS 输入键图和 LAMMPS data 输出键图，并在两者
同时可用但不一致时拒绝发布。最小镜像几何 QC 算法没有改变。

## 2026-09-28: 退火后 uniformity QC 内置化与正式动力学子阶段续跑

四套生产服务器 dry2d 运行均已完成 11 ns 正式 GROMACS 退火、checkpoint 转换、
post-EM 和共价几何硬检查，却在最后的 uniformity QC 同时失败。直接原因是
`scripts/generalized_dry_membrane_qc.py` 通过 `importlib` 从 CrossParGen 仓库外的
`Algorithms_for_building_2D_membrane/dry_membrane_qc_v5.py` 加载实现。该文件只存在于
开发机的历史目录，没有进入 GitHub、Python 包或 wheel，因此开发目录布局偶然掩盖了
不可移植依赖。

所需算法现固定在可安装模块 `crosspargen.dry_membrane_uniformity_qc` 中，脚本入口只做
正常包内 import。运行审计绑定实现模块/路径/源码 SHA256、输入 GRO、可选 xlink
summary、参数、输出 TSV 和有限数值检查；输入、实现、配置或输出任一变化都会使旧结果
失效。`doctor` 的 dry2d profiles 现在实际导入该模块并运行最小自检，同时拒绝实现来源
逃出 `crosspargen` 包目录。隔离测试只复制最小可安装包到没有任何兄弟项目的临时目录，
并通过真实 subprocess 生成候选分数，防止开发机外部目录再次掩盖缺陷。

正式退火的恢复证据也从单一 `accepted` 拆为动力学、post-EM、硬几何 QC、uniformity
QC 和最终 acceptance。只要 11 ns 分段记录全部 `advanced=true`/`returncode=0`、达到
目标时间，且 TPR/CPT/终态 GRO、输入 topology/坐标和 post-EM 证据兼容，恢复计划就把
动力学标记为 `migrated_valid`，action 为
`reuse_dynamics_and_rerun_post_qc`。执行器在该路径中不会重写退火输入，也不会调用
pre-EM、分段退火或 post-EM `mdrun`，只重新包装终态并执行缺失的退火后 QC。审计显式
记录 `formal_dynamics_reused=true` 和
`formal_dynamics_mdrun_invocations_current_run=0`。均匀性 report-only 仍完整记录严格阈值
结果，但阈值超限不成为硬失败；工具异常、缺失输出、NaN 或 provenance 错误仍然失败。

## 2026-09-29: 成品拓扑便携发布与周期均匀性语义修正

四套 dry2d 成品检查发现，运行阶段的 formal topology bundle 虽然完整，但
`best_observed_final_qc` 和 `make_membrane_crosslinked` 曾只复制 `topol.top`。其中保留的
绝对 force-field include 依赖原 run-dir，且局部 `crosspargen_wall_atomtypes.itp`、
`posre.itp` 等 closure 可能没有一起发布；移动成品后 `grompp` 会因缺 include 失败。
最终 dry2d、adaptive QC 和 bulk3d 发布现在统一使用 topology bundle materializer。
位于显式 package resolver root 内的绝对 include 会被复制并改写为相对路径；外部任意
绝对依赖直接拒绝。目标 bundle 必须在不提供 resolver root 时仍能递归闭合，且全部为
普通文件，并记录逐文件与 aggregate SHA256。

旧 uniformity QC 还存在两个统计语义问题。第一，固定在盒原点的 XY 网格会使同一周期
结构仅因整体 wrap 平移而得到不同 CV，甚至跨过 0.40 门槛。新版先做周期平移协变的
中心化，再跨一个网格单元采样多个 origin phase，记录均值、最小值和最大值。第二，旧
`chain_metrics` 把追加在聚合物之后的 XLK 残基计入链残基总数，改变了每链分块；现在
明确排除交联剂，并用周期 XY 中心和最小镜像端到端方向计算链指标。严格阈值集中在
uniformity 模块，选择器与 QC 不再各自复制一份常数。

QC implementation version 因此升级。旧版本均匀性/选择审计不会直接作为当前终态复用，
但 formal dynamics、post-EM 和其他兼容阶段仍按独立审计复用，只重跑便宜的 uniformity
QC 与最终发布。`--uniformity-report-only` 继续保留全部严格检查结果，超阈值只报告；
缺输入、非有限数值、provenance 错误和 topology bundle 不完整仍为硬错误。

## 2026-09-29: 服务器便携部署身份与升级边界澄清

本次讨论纠正了“源码仓库等同于服务器安装”的错误判断。用户此前提供 `gmx.sh` 作为
集群任务脚本范例，随后形成的是面向 Slurm 的离线便携 bundle，而不是在服务器 Conda
中针对当前 Git checkout 执行的 editable installation。服务器上的历史运行时实际位于：

```text
/store/users/terry/work/membrane_project/membrane_simulation/Crosslink_everything/
xpoly_mainline_20260921/dist/xpoly-slurm-bundle
```

本机通过挂载盘看到的同一目录为：

```text
/scratch/shared/terry/work/membrane_project/membrane_simulation/Crosslink_everything/
xpoly_mainline_20260921/dist/xpoly-slurm-bundle
```

该目录的 `.runtime_path` 为 `./`，表示环境原地展开；主环境、QM sidecar 和
LAMMPS/OpenMPI sidecar 分别位于 `envs/main`、`envs/qm` 和 `envs/lammps`，冻结的运行
源码位于 `app/`。入口是 `activate_xpoly.sh`，Slurm 提交由
`submit_xpoly_job.sh`、`submit_xpoly.slurm` 和 `job_command.sh` 共同完成。服务器 smoke
任务目录 `/store/users/terry/xpoly-jobs/bundle_smoke` 及作业 `1980757` 的输出进一步证明
了该部署路径。manifest 显示此 bundle 创建于 2026-09-21，打包来源是当时的
`xpoly-gpu`、`xpoly-qm`、`xpoly-lammps`，因此它是旧 xpoly 时代的不可变运行快照。

当前 GitHub 源码仓库在服务器上的路径
`/store/users/terry/work/.../CrossParGen_to_github_0`，以及本机映射
`/scratch/shared/terry/work/.../CrossParGen_to_github_0`，只代表同一 Git 工作树的两种
挂载路径；更新该工作树不会更新旧 bundle 内的 `app/` 或三个已打包环境。反过来，直接
在旧 bundle 中执行 `pip install -e` 也会破坏其离线、可审计和可回滚的部署合同。

后续升级策略应是：由当前已验证的 CrossParGen checkout 重新生成带版本/commit 身份的
`crosspargen-slurm-bundle`，在 `/store` 的新目录中并行安装，先通过计算节点 strict
doctor 和最小任务验证，再切换提交脚本；旧 `xpoly-slurm-bundle` 在确认没有运行中作业
且新版验证完成前保留为回滚点。不得先删除旧运行时，也不得把源码仓库路径误报为已部署
环境路径。

## 持续讨论记录约定

用户再次确认：CrossParGen 项目后续每一轮实质性讨论都必须同步记录在本文件中，而不能
只在代码修改完成时补写总结。记录范围包括需求变化、问题报告、运行证据、根因判断、
设计取舍、被否决的方案、恢复/部署策略、路径与环境纠正、验证结果以及尚未实施的决定。
若用户在代码工作进行期间插入问题，该问题及答复形成的有效工程结论同样需要记录。每次
记录应明确日期和上下文，并区分已经实现、仅达成共识、仍待验证三种状态，避免后续把
讨论建议误当成已发布行为。

## 2026-09-29: 当前 CrossParGen Slurm bundle 的重建与运行时闭包检查

用户要求当前 `CrossParGen_to_github_0` 也具备与旧 xpoly 服务器部署等价的 Slurm
bundle。已达成的部署方案是：保留旧 `xpoly-slurm-bundle` 作为回滚点，在当前仓库
`dist/` 生成按 Git commit 命名的新归档，并只在服务器侧按 `/store` 的真实路径展开；
不得在本机 `/scratch/shared` 映射路径执行 `conda-unpack`，否则绝对前缀会绑定到错误的
挂载名称。新版先在独立目录通过计算节点 strict doctor 和最小 Slurm 任务，再切换正式
提交脚本。12 核生产任务可在提交时覆盖 Slurm CPU 参数，任务命令仍显式传递
`--gromacs-ntomp 12 --lammps-ranks 12`。

首次生成的候选归档在安装前内容审计中被判定不可发布：`conda-pack` 使用
`--ignore-editable-packages`，但 runtime source copier 只复制了 `crosspargen/`、
`configs/` 和 `scripts/`，遗漏 doctor 与正式 cleanup 要求的 `pe_cc_smoke/`。这会导致
服务器 strict doctor 在没有开发机 editable checkout 时失败。该问题不是环境依赖故障，
而是 bundle 应用源码闭包不完整；缺陷候选归档不得部署。

实现决定是把 `pe_cc_smoke/` 和兼容入口 `xpoly_mainline/` 纳入 `app/`，仍排除
`__pycache__` 和字节码，并在测试中直接检查 tar 成员。manifest 同时新增源码 Git 完整
commit、短 commit 和 tracked-worktree dirty 状态，避免版本身份只存在于人工文件名中。
修复后的归档必须重新打包、核对外层 SHA256、检查内部 manifest 和源码成员后，才进入
服务器安装验证。

实现状态：已完成。运行时闭包修复提交为
`504a7c7118af7288de21ffdba7b651a520123958`，bundle 专项测试为 `7 passed`，全量回归为
`572 passed, 8 skipped`。最终归档为
`dist/crosspargen-slurm-bundle-504a7c7.tar`，大小 `2,551,070,720` 字节，SHA256 为
`123e7b08c795c9d4c4fd2c1dc805526ba690c0ebac8d38fbac1d119b59f4ac25`。内部 manifest
记录同一完整 commit 且 `tracked_worktree_dirty=false`；归档已确认包含
`crosspargen/`、`pe_cc_smoke/`、`xpoly_mainline/` 和包内 uniformity QC，不含 Python
缓存，抽查的 `slurm_bundle.py` 与当前源码哈希一致。旧服务器 bundle 尚未删除，新归档
尚未在服务器路径解包；下一状态是服务器侧安装、login-node auto doctor 和 compute-node
GPU doctor/smoke 验证。首次缺陷候选明确标记为不可部署。

## 2026-09-29: 非共享挂载服务器的源码更新与 bundle 传输边界

用户确认还需要更新另一台与开发服务器没有共享挂载关系的服务器。部署结论是必须区分
源码更新和 Slurm bundle 部署：该服务器现有 `/home/hlyu/CrossParGen` 是 editable
installation，可通过 `git pull --ff-only` 更新源码，并在 `crosspargen-gpu` 环境中再次
执行 `python -m pip install -e .`，以同步包元数据和入口点；随后必须核对 Git commit、
editable project location，并运行 strict doctor。这个操作不会取得 `dist/` 下的 Slurm
bundle，因为约 2.4 GB 的归档是被 Git 忽略的部署产物，没有上传到 GitHub。

如果非共享服务器也需要新的 Slurm bundle，必须从开发服务器使用 `rsync` 或 `scp`
单独传输 `crosspargen-slurm-bundle-504a7c7.tar` 及其 `.sha256` 文件，在目标服务器校验
SHA256 后再解包和运行 `install_on_server.sh`。不得传输或部署已经标记为
`INVALID_DO_NOT_DEPLOY` 的 `8f46681` 候选。旧环境和旧 bundle 应保留到新版本 strict
doctor 与计算节点 smoke job 均通过后再决定是否移除。目前状态：更新/传输命令已明确，
非共享服务器上的实际执行和验证仍待用户完成。

用户随后明确了服务器角色：非共享服务器 `zjts-l40s` 不部署 Slurm bundle，该主机继续
使用 `/home/hlyu/CrossParGen` 的 editable installation，并由用户通过 `nohup` 直接启动
任务。因此该主机只需要执行 Git 快进更新、`pip install -e .` 和 strict doctor 验证；
不得再把 bundle 传输、`install_on_server.sh` 或 `sbatch` 作为其正常更新步骤。当前新建的
Slurm bundle 面向具有 Slurm 且通过 `/store` 访问共享存储的服务器部署场景。这个决定只
改变部署方式，不改变 dry2d 命令本身的资源参数；`zjts-l40s` 的 nohup 启动脚本仍应负责
GPU选择、CPU affinity、日志重定向和退出状态记录。目前状态：服务器角色划分已确认，
`zjts-l40s` 的 bundle 部署取消。

## 2026-09-29: zjts-l40s 更新后的 doctor 结果解释

用户在 `zjts-l40s` 将 `/home/hlyu/CrossParGen` 从 `c902308` 快进到 `20c2209`，并在
`crosspargen-gpu` 中成功重新执行 editable installation。`pip show` 确认 editable
project location 为 `/home/hlyu/CrossParGen`。随后 strict `auto-dry2d` doctor 完整通过：
GROMACS、LAMMPS/OpenMPI sidecar、QM、xTB、cleanup runtime、pinned selector 和包内
uniformity QC 均为 pass，`success=True`、`failures=0`。因此常规 dry2d 安装本身已经可用。

同一交互式 shell 的 strict `gpu-dry2d` doctor 显示 `failures=3`。该 profile 的含义不是
“主机存在 NVIDIA GPU”，而是要求当前进程已有外部分配的 `CUDA_VISIBLE_DEVICES`，同时
要求 GROMACS CUDA build 以及 LAMMPS soft GPU/Kokkos 的 native cubin 与声明的
`CROSSPARGEN_GPU_ARCH` 全部通过。此前该主机已实测 LAMMPS Kokkos CUDA 架构不匹配并
由 `auto` 模式正确回退到多 rank CPU，因此 GPU-only profile 失败可能是已知能力边界，
不能据此判定整个安装失败。下一步应从 `crosspargen_gpu_doctor.json` 读取精确 `failures`
和 `capabilities`，并区分未设置 GPU 可见性与 LAMMPS binary 架构不兼容；不得盲目重装
整个 CrossParGen 环境。生产 nohup 仍应使用资源分配脚本设置 GPU 可见性，并采用
`--lammps-acceleration auto` 保留经验证的 CPU fallback。

用户随后读取了 `crosspargen_gpu_doctor.json`，三个精确失败项为
`capability:nvidia-gpu-visible`、`capability:lammps-soft-gpu-acceleration` 和
`capability:lammps-gpu-runtime-safety`。能力审计确认 GROMACS 为 CUDA build，但当前
交互式 shell 的 `CUDA_VISIBLE_DEVICES` 为空；LAMMPS 静态 cubin 检查只发现 `sm_50`，
且未声明期望架构。目标 GPU 是 L40S（Ada，`sm_89`），所以现有 LAMMPS binary 不能被
批准为该 GPU 的安全执行路径。由于静态架构预检先失败，doctor 按 fail-closed 策略跳过
会触碰 CUDA runtime 的 LAMMPS help probe，因此审计中的 GPU/Kokkos package/style 字段
为 false；这不改变 `sm_50` 与 `sm_89` 不兼容的根结论。

最终运行判定：`zjts-l40s` 当前支持 CUDA GROMACS，并继续使用 CrossParGen 已验证的
LAMMPS 12-rank CPU fallback；生产 nohup 任务使用 `--lammps-acceleration auto`，由外层
资源分配脚本设置实际分配的 `CUDA_VISIBLE_DEVICES`。strict `gpu-dry2d` 作为“包括
LAMMPS GPU 在内全部 GPU 能力必须通过”的 profile，在当前 binary 上保持失败是正确行为，
不应通过伪造 `CROSSPARGEN_GPU_ARCH` 或放宽安全检查来强制通过。只有重新构建包含
`sm_89` native cubin 的 LAMMPS 后，才应重新验收该 profile。

## 2026-09-29: 共享存储 Slurm 制膜提交路径与混合 GPU/CPU 预检

用户决定下一阶段专门建立具有共享硬盘的 Slurm 服务器制膜流程。现场证据确认登录机
`u002` 将 NFS 映射为 `/scratch/shared/terry`，而计算节点将同一目录映射为
`/store/users/terry`；旧 bundle smoke job `1980757` 在 `v005` 上也记录了 `/store` 前缀。
因此 relocatable Conda 环境必须由计算节点按 `/store` 视图运行 `conda-unpack`，不得在
`u002` 的 `/scratch/shared` 视图直接安装。Slurm `gpu` 分区当前包含 `v005` 至 `v008`
及 `w000`，每节点提供 GPU，24 个 effective CPU；现有制膜资源目标仍为每任务 1 GPU、
12 个物理 CPU 和 32 GiB 内存，并保持 `--threads-per-core=1`。

旧服务器 `gmx.sh` 与当前 bundle 都采用持久目录到 `/scratch/$USER` 的 staging 模式；新
bundle 额外在正常完成、失败、TERM 和 Slurm 的 USR1 预警时 rsync 回共享存储。四套
`system091/181/271/361_crosspargen_dry2d_transfer_20260924` 及其 `.cpgpkg` 已在共享盘，
正式任务应为每个体系建立独立 job directory，使用相对 `.cpgpkg` 和 run-dir，避免共享
scratch 运行间相互覆盖。旧 transfer 脚本仍使用 legacy `--annealing-ntomp` 且没有显式
12-rank LAMMPS 参数；新的 Slurm job command 应改用 `--gromacs-ntomp 12` 和
`--lammps-cpu-ranks 12`，并保留 `--lammps-acceleration auto`。

检查还发现 bundle 原模板默认执行 strict `gpu-dry2d`，该 profile 要求 GROMACS 和
LAMMPS 都能通过 GPU gate，不符合“GROMACS GPU + LAMMPS 可安全 CPU fallback”的正式
策略。已实现新的 `gromacs-gpu-dry2d` profile：它仍要求计算节点实际分配
`CUDA_VISIBLE_DEVICES` 且 GROMACS 为 CUDA build，同时继续检查 LAMMPS/OpenMPI 工具
完整性，但不把 LAMMPS GPU cubin 不匹配作为失败；完整 `gpu-dry2d` 不放宽。Slurm
模板默认使用新 profile，也允许通过 `CROSSPARGEN_GPU_DOCTOR_PROFILE=gpu-dry2d`
显式要求全 GPU。doctor 终端现在直接列出 capability failures，不再只显示失败计数。
针对 doctor 和 bundle 的测试为 `19 passed`；全量回归、提交、新 bundle 重建以及实际
计算节点安装/smoke 尚待完成，当前不得提交正式制膜任务。

在生成首个混合预检候选包后，安装规划进一步暴露 submit-host/compute-node 路径不一致：
原 submission wrapper 会把 `u002` 解析出的 `/scratch/shared/...` bundle 和 job 路径直接
传给计算节点，而节点只存在 `/store/users/...`，同时 Slurm 默认工作目录也可能指向节点
不可见的提交端路径。该候选虽然内容完整，但不应作为当前集群最终发布包。实现已继续
修改为分别接受 `CROSSPARGEN_COMPUTE_BUNDLE_ROOT` 和
`CROSSPARGEN_COMPUTE_JOB_DIR`：wrapper 在提交端验证本地视图，随后把计算节点视图作为
两个显式 batch 参数传入，并通过 `sbatch --chdir` 设置计算节点工作目录。相同挂载路径的
集群仍无需设置这两个变量。路径映射专项测试连同 doctor 测试仍为 `19 passed`；需要从
包含该修复的新干净 commit 再生成最终归档。

双路径修复已提交为 `7e8006643aa61c6734cb7a8ee51bab306e54d81a`，提交前全量回归
为 `573 passed, 8 skipped`。由该干净提交生成的最终候选是
`dist/crosspargen-slurm-bundle-7e80066.tar`，大小 `2,551,080,960` 字节，SHA256 为
`9141699820ef93b451f0f2c5d5a316af859cd5d193fa4d111541943423a89db7`；内部 manifest
确认 commit=`7e80066`、`tracked_worktree_dirty=false`、GROMACS 2024.5 CUDA 和
AVX2_256。归档中的 submission wrapper 已抽查确认包含 compute bundle/job path 和
`sbatch --chdir`，batch script 默认使用 `gromacs-gpu-dry2d`。先前 `2ea0df4` 候选已
标记为 `SUPERSEDED_DO_NOT_DEPLOY`。

已在 `dist/install_bundle_7e80066.slurm` 生成站点专用短时安装脚本。它不申请 GPU、不
运行制膜，只在普通计算节点用 `/store/users/terry/...` 校验外层 SHA256、展开归档、运行
`install_on_server.sh`/`conda-unpack`、导入 `crosspargen` 与 `pe_cc_smoke`，并执行 strict
`auto-dry2d` doctor。安装 release 为
`.../dist/server-releases/7e80066`。当前状态：脚本已生成但尚未提交；必须先观察安装作业
成功，再建立 GPU compute-node smoke job，smoke 通过前仍不得启动正式制膜。

用户纠正了目标节点约束：新 bundle 的安装验收和后续正式制膜必须在 `w000` 上执行，
不能由 `gpu` 分区任意选择 `v005` 至 `v008`。用户当前已直接登录 `w000`，工作目录为
`/store/users/terry/work/membrane_project/membrane_simulation/Crosslink_everything/
CrossParGen_to_github_0/dist`，因此这里已经是计算节点的正确 `/store` 路径视图，可以直接
解包并运行 `install_on_server.sh`，无需经过 `u002` 的 `/scratch/shared` 映射。若仍通过
Slurm 执行安装或 smoke，必须显式指定 `--partition=gpu --nodelist=w000`。

资源审计显示 `w000` 有 24 个 effective CPU、`ThreadsPerCore=2`、12 个物理核心、1 块
GPU 和约 63.2 GB Slurm RealMemory。因此正式单任务采用 `--cpus-per-task=12`、
`--threads-per-core=1`、`--gres=gpu:1` 和 `--mem=32G`，与 CrossParGen 的
`--gromacs-ntomp 12 --lammps-cpu-ranks 12` 对齐。站点安装脚本已相应从 `normal` 分区
改为 `gpu` 并固定 `w000`；此前关于任意 GPU 节点调度的建议由本条约束取代。

实际安装作业 `2009873` 已在 `w000` 完成。stdout 依次确认外层 bundle 及 main、QM、
LAMMPS 三个内嵌归档 SHA256 全部 `OK`；由于直接向 NFS `/store` 展开大量小文件，main
环境解压阶段约耗时十分钟，进程处于 NFS RPC 等待而非死锁，随后依次完成 QM 和 LAMMPS。
最终运行时安装在 `dist/server-releases/7e80066/runtime`，bundle 的 `.runtime_path`、运行时
安装 marker 和 `install_doctor.json` 均已生成。包内 `crosspargen` 与 `pe_cc_smoke` 从
`/store/.../crosspargen-slurm-bundle/app` 成功导入，strict `auto-dry2d` doctor 报告
`success=True`、`failures=0`、`warnings=0`，安装 stderr 为空。当前状态：bundle 服务器
安装门槛已通过；下一步是固定 `w000`、申请 1 GPU 与 12 个物理 CPU 的计算节点 smoke，
smoke 通过后才能建立正式体系作业。

固定 `w000` 的计算节点 smoke 作业 `2009999` 已产生结果，但在约 3 秒后以
`ExitCode=2:0` 退出。Slurm 资源分配本身符合要求：节点为 `w000`，申请 1 GPU、每任务
12 个物理 CPU、32 GiB 内存并启用 exclusive；作业先生成的 `auto-dry2d` doctor 审计也
已经证明 GPU 可见（token `0`）、GROMACS 为 CUDA build，且基础运行时完整。因此这不是
CUDA、GROMACS、LAMMPS CPU fallback 或 bundle 安装失败。

直接根因是 doctor 实现已经注册 `gromacs-gpu-dry2d`，但 `crosspargen doctor` 的 argparse
`choices` 仍维护一份旧的硬编码列表，遗漏了该 profile。smoke 的第二次 doctor 因而在进入
能力检查前即以参数错误退出。该注册逻辑现改为直接读取唯一的
`doctor.PROFILE_REQUIREMENTS`，并增加真实 parser 回归测试，防止实现与 CLI 再次漂移。

排查同时确认一个独立的 Slurm 日志生命周期缺陷。旧模板把 `%x_%j.out/.err` 放在持久 job
目录根部，而该目录会整体复制到 scratch，并在退出 trap 中 rsync 回原目录；rsync 可能在
Slurm 仍持有日志文件描述符时替换其路径，导致用户看到的日志停在同步前，掩盖真正的参数
错误及后续同步消息。新模板将 stdout/stderr 固定在持久目录的 `slurm_logs/`，submission
wrapper 在 `sbatch` 前创建该目录，且两个方向的 rsync 都明确排除它。针对性 doctor/bundle
测试为 `20 passed`。现有 `7e80066` 部署不能作为正式制膜版本；需在完整回归通过后生成、
安装新的不可变 bundle，并重新执行同一计算节点 smoke。smoke 通过前仍不得启动正式制膜。

CLI/profile 与日志修复提交为 `8d697351b009c2b40fa4b794f533247ad366608a`，全量回归为
`574 passed, 8 skipped`。由该提交生成的 bundle
`crosspargen-slurm-bundle-8d69735.tar` 大小为 `2,551,080,960` 字节，SHA256 为
`1d8c4868a61ae761c11850ff4eeb4e76b793e9ef44141b09e84d67cb9c8fc821`；内部 manifest
确认 commit 正确、工作树干净、GROMACS 2024.5 CUDA/AVX2_256。

该 bundle 的首次固定节点安装作业 `2010005` 完成了全部归档校验与三个环境解压，但最终
以状态 1 退出，未进入包导入和 doctor。短时 validation-only 作业 `2010025` 随后给出精确
失败行：`activate` 中的 `type deactivate`。原因是 `sbatch` 从提交 shell 继承了外部
`CONDA_PREFIX`，而干净的非交互 batch shell 没有 `deactivate` 函数；conda-pack 的激活器
本来会先让 `type deactivate` 返回 1、再读取 `$?` 决定是否调用它，但调用方的
`set -e` 会在读取状态前直接退出。交互 SSH 因 base Conda 已定义 `deactivate`，所以不能
复现这一问题。手工在 `w000` 激活完整 release 后，包内导入和 strict `auto-dry2d` doctor
均已通过，证明环境内容没有损坏。

bundle activation wrapper 现进一步保存调用方的 `errexit`、`nounset` 和 `ERR` trap，
仅在执行 conda-pack activation 的受控区间暂时关闭这些严格语义，随后原样恢复；真正的
activation 非零返回仍会传播为硬错误。新增回归精确模拟“继承外部 `CONDA_PREFIX`、没有
`deactivate`、启用 `set -Eeuo pipefail` 与 ERR trap”的 Slurm shell，针对性测试仍为
`20 passed`。必须从包含此修复的下一干净提交重新生成最终 bundle，不能把已展开的
`8d69735` release 直接认定为正式发布版本。

strict-shell activation 修复提交为 `13bd89ef4e581a15ca7d238da6fb0f7f40cb1067`，提交前
再次完成 `574 passed, 8 skipped`、`compileall` 和 `git diff --check`。最终 bundle
`crosspargen-slurm-bundle-13bd89e.tar` 大小为 `2,551,080,960` 字节，SHA256 为
`3d13207583ca7a0dcf72d3770ab89e4cee66636f01d688972953134c081dee39`；manifest 记录
commit=`13bd89e`、`tracked_worktree_dirty=false`、GROMACS 2024.5 CUDA/AVX2_256。

固定 `w000` 的最终安装作业 `2010031` 以 `COMPLETED`、`ExitCode=0:0` 结束，运行
19 分 27 秒。三个环境校验与解压完成后，同一干净 Slurm shell 中的 activation、包内
`crosspargen`/`pe_cc_smoke` 导入以及 strict `auto-dry2d` doctor 全部通过，最终 release 为
`dist/server-releases/13bd89e`。

随后提交的真实计算节点 capability smoke 为 `2010047`，同样以 `COMPLETED`、
`ExitCode=0:0` 结束。资源审计确认固定节点 `w000`、1 GPU、12 个物理 CPU、32 GiB、
exclusive；作业内 `CUDA_VISIBLE_DEVICES=0`，GPU 是 NVIDIA RTX 6000 Ada Generation，
GROMACS 2024.5 报告 CUDA support 且包含 `sm_89` native code。模板的 strict
`auto-dry2d` 与 `gromacs-gpu-dry2d` doctor、job command 自身再次执行的
`gromacs-gpu-dry2d` doctor 均为 `success=True`、零 failures/warnings，三个审计均已从
scratch 同步回持久 job 目录。stderr 为 0 字节。

新日志生命周期也在真实失败后重新验收：stdout/stderr 位于持久
`slurm_logs/cpg-smoke-13bd89e_2010047.*`，stdout 完整保留了末尾 PASS 和
`synchronizing scratch results back`，证明 exit-time rsync 不再替换 Slurm 正在写入的
日志路径。至此 `13bd89e` bundle 已通过源码回归、不可变归档校验、固定节点安装、严格
非交互激活、GPU/CPU 资源分配和 compute-node doctor 门槛，可以开始建立正式制膜 job
目录；旧 `7e80066` 与 `8d69735` release 仅保留作审计，不应再用于新生产任务。

## 2026-09-29: v005-v008 共享 bundle 可见性与节点兼容性

用户询问安装在固定节点 `w000` 所见 `/store` 路径下的 `13bd89e` bundle 是否能被 GPU
队列的 `v005` 至 `v008` 调用。逐节点短 batch 探针确认四个 v 节点的 `/store` 都不是由
`w000` 导出，而是统一挂载 `n001:/store`，文件系统为 NFSv4.2；各节点 client address
分别不同但服务端地址同为 `192.168.110.30`。四节点读取的
`bundle_manifest.json` SHA256 完全一致：
`cbcee74bb137690418270218196ae3a4413b021229d33d3d434ff10e5f1dcc4f`。因此 runtime 安装
位置与 bundle 代码对全部节点是同一共享对象，不需要在每个节点重复安装。
四节点 CPU 为 Intel Core i9-14900K/KF，均提供 bundle 所需 AVX2；Slurm 当前配置为每节点
24 个 CPU，正式任务仍按 12 个物理 CPU 和 `--threads-per-core=1` 申请。

最初探针错误使用提交端 `SLURM_SUBMIT_DIR=/scratch/shared/...` 写 doctor JSON，在 v 节点
因该路径不存在而失败；这只是探针路径错误，包内 `crosspargen`/`pe_cc_smoke` 导入已经
成功。改用计算节点 `/store/.../dist/vnode-probes` 审计路径并将工作目录设为 `/tmp` 后，
作业 `2010159`、`2010160`、`2010161`、`2010163` 分别在 v005-v008 全部通过 strict
`auto-dry2d` doctor，均为 `success=True`、零 failures/warnings。该现象也再次证明正式
submission wrapper 必须继续传入 `CROSSPARGEN_COMPUTE_JOB_DIR` 并使用 `sbatch --chdir`
的双路径设计，不能直接依赖提交端 `SLURM_SUBMIT_DIR`。

进一步的 1-GPU 探针在空闲节点 v006（作业 `2010166`）和 v007（作业 `2010168`）通过。
两节点分配到的 GPU 均为 NVIDIA GeForce RTX 4090 D、compute capability 8.9、driver
550.144.03；bundle 中 GROMACS 2024.5 报告 CUDA driver/runtime 12.4，strict
`gromacs-gpu-dry2d` 均为 `success=True`。v005 当时两块 GPU 均被其他任务占用，v008
唯一 GPU 已被长期任务占用，因此对应探针 `2010165`、`2010169` 保持 pending，随后已主动
取消以免污染队列。当前结论是：四个 v 节点均可直接调用同一 bundle，v006/v007 的正式
GROMACS GPU 路径已实测；v005/v008 无需重新安装，但应在 GPU 空闲后运行同一短 GPU
doctor smoke，才能把其 GPU 路径提升为已验证状态。LAMMPS 仍应使用 `auto`，在 GPU
架构不满足其独立安全门槛时回退到已验证的多 rank CPU 路径。

用户进一步询问共享 NFS 上的 bundle 是否会降低正式计算速度。当前设计有意把只读程序、
Python 包和共享库保留在 `/store`，但在 batch 开始时将每个独立 job directory 同步到节点
本地 `/scratch/$USER`，随后在 scratch 上读写坐标、拓扑、轨迹、checkpoint、日志和临时
文件；退出时再增量 rsync 回 `/store`。因此 NFS 主要承担一次性的 executable/library
加载和作业开始/结束同步，不位于 GROMACS GPU kernel、LAMMPS CPU ranks 或 Python 内存
算法的主计算路径。Linux 页缓存也会复用同一节点已经读取的只读库。

实际 Slurm accounting 显示 v006 的完整 GPU capability smoke（bundle activation、包导入、
doctor 和 GROMACS CUDA 检查）运行 1 秒，v007 运行 2 秒，当前负载下未观察到有意义的运行时
加载瓶颈。把约数 GB 的整个 relocatable runtime 在每个作业开始时再次复制到 scratch 反而
会增加 NFS 流量、启动时间和失败面，因此不采用这种方案。需要关注的性能边界是大 run-dir
的 staging：首次运行或含大量旧轨迹的恢复目录可能在开始和退出时额外消耗数分钟，且多个
任务同时启动会形成 NFS 突发流量。正式长任务的建议是保持现有本地 scratch staging，四套
任务错开约 30 至 60 秒提交，并避免把不需要续跑的大历史轨迹放入 job directory；不能为了
减少 staging 而直接在共享 NFS 上执行高频轨迹写入。

用户随后指出上述性能结论仍需收紧：工作目录位于 scratch 并不等于运行时完全脱离 NFS。
当前 bundle batch 脚本先从 `/store/.../server-releases/13bd89e/runtime` 激活 main、QM 和
LAMMPS 环境，再把 job directory 同步到本地 scratch；因此 Python 解释器、`.py` 模块、
`.so` 动态库、GROMACS/LAMMPS 可执行文件以及 bundle `app/` 代码仍从 NFS 初次加载。
Python import 的大量 `stat/open/read` 小文件操作、每个新子进程的动态库解析以及多个作业
并发冷启动都可能受到 NFS metadata latency 影响。此前 v006/v007 的 1–2 秒 smoke 只能
证明当时页缓存和 NFS 负载下启动正常，不能作为正式冷缓存或多任务并发性能上界。

更准确的分层判断是：位于本地 scratch 的 GROMACS `mdrun`/LAMMPS 主循环及轨迹、坐标、
checkpoint 高频 I/O 基本不受 NFS 影响；作业开始/结束的 job staging 明确受 NFS 影响；
运行期间每次从 `/store` 启动 Python/GROMACS/LAMMPS 或延迟导入新模块也会周期性触发 NFS，
通常远小于长时间 MD kernel，但在大量短阶段、候选循环或并发启动时可能可见。共享安装耗时
约 19 分钟本身也说明“小文件写入 NFS”代价很高，不能据短 smoke 将其忽略。

若以性能确定性为目标，后续可增加按 release 隔离的节点本地 runtime cache，例如
`/scratch/$USER/.crosspargen-runtime-cache/13bd89e`：从 `/store` 顺序读取已校验的单个环境
归档，在本地临时目录解压并运行 `conda-unpack`，同时缓存 bundle `app/`，验证 archive/
manifest SHA256 后原子 rename，最后写 completed marker。使用 `flock` 保证同一节点多个
作业只部署一次；后续作业通过现有 `CROSSPARGEN_BUNDLE_RUNTIME` 及新增的 app-root override
全部从本地 cache 运行。未完成目录不得复用，cache 不应被每个 job 的退出 trap 删除。
这一设计会把首次部署后的 Python、动态库、GROMACS 和 LAMMPS 加载也移出 NFS，但需要
额外节点 scratch 容量和缓存清理策略。该优化在用户确认前不修改已验收的 `13bd89e` bundle。

## 2026-09-29: 每作业本地 bundle/runtime 与退出时可靠回传

用户最终选择不采用跨作业长期保留的节点 cache，而是让每个 Slurm 作业在其唯一
`/scratch/$USER/CrossParGen-$SLURM_JOB_ID.*` 临时树中同时放置 bundle、解包后的三个运行
环境、科学工作目录和临时目录。理由是这一方案生命周期更直观：每个作业都从共享 `/store`
顺序读取同一已校验 bundle，Python、模块、动态库、GROMACS 和 LAMMPS 随后全部从本地
scratch 加载；作业结束后不留下需要版本淘汰或锁协调的节点 cache。代价是每个作业都要再次
传输约 2.5 GB 压缩 bundle 并在本地解包，且 scratch 峰值必须同时容纳压缩归档、展开环境、
工作数据和临时文件。对于长时间制膜任务，该一次性成本换取了运行期不反复访问 NFS 小文件。

据此修改 Slurm 模板：在激活 CrossParGen 前先将共享 bundle rsync 到该作业的
`crosspargen-slurm-bundle/`，使用本地 `install_on_server.sh` 将环境展开到同一临时树的
`runtime/`，显式验证 `CROSSPARGEN_BUNDLE_ROOT` 和 `CONDA_PREFIX` 均指向本地路径，再把
持久 job directory 同步到 `work/` 并从那里执行。退出 trap 统一覆盖正常完成、命令错误、
`HUP`、`INT`、`TERM` 和 Slurm 提前五分钟发出的 `USR1`。所有科学产物只从 `work/` 回传到
原提交目录；bundle/runtime 是可从持久发布包重建的副本，不回传。只有 rsync 成功后才删除
整个临时树；回传失败时以状态 74 退出并保留 scratch，防止清理唯一结果。

为用户主动取消新增 `cancel_crosspargen_job.sh JOB_ID`。它执行
`scancel --batch --signal=USR1`，只通知 batch shell；batch shell 向计算子进程组发送 `TERM`，
默认等待最多 120 秒供 GROMACS/LAMMPS 写 checkpoint，必要时再强制停止，然后进入同一个
回传与清理路径。普通 `scancel` 的 `TERM` 仍被处理，但站点可能在 `KillWait` 后发送
`SIGKILL`，因此大目录回传优先使用该 helper。必须保留的物理边界是：`SIGKILL`、计算节点
崩溃/断电或共享文件系统同时失效时，任何 shell trap 都无法执行，不能宣称绝对零丢失。

新增真实 shell 回归不只检查脚本文本，而是用最小伪 bundle 执行生成的 batch 模板。正常
退出、返回非零错误以及运行中收到 `USR1` 三种路径都验证了结果回到持久目录、原退出状态
得到保留且 scratch 临时树删除；另用伪 `scancel` 验证取消 helper 精确发出
`--batch --signal=USR1`。bundle 归档测试也要求包含该取消脚本。

实现提交 `3b20388bb82ba8a87ae3ac03aad54fd2f420f17d` 后，完整测试为 `578 passed,
8 skipped`，针对 Slurm/doctor 的测试为 `24 passed`，compileall 和 diff whitespace 检查通过。
由该 clean commit 构建的新归档为 `dist/crosspargen-slurm-bundle-3b20388.tar`，大小
`2,551,091,200` 字节，SHA256 为
`b0cf3d4d6d8daa808e27bf40276219f4e2252dcf7b06a876db6959eaaef71c4b`；manifest 明确记录
同一完整 commit 且 tracked worktree clean，归档包含 `cancel_crosspargen_job.sh`。

固定节点安装作业 `2010193` 在 `w000` 完成，状态 `COMPLETED 0:0`、耗时 `18:53`，共享
release 为 `dist/server-releases/3b20388`，strict `auto-dry2d` doctor 为 `success=True`，
安装 stderr 为 0 字节。随后 `w000` 的 GPU 被其他用户占用，最初 pending smoke `2010209`
已取消，避免继续等待资源；这不影响从 `w000` 提交到共享 `/store` 可见的其他计算节点。

替代 smoke `2010213` 从 `w000` 提交到已验证的 `v006`，在 57 秒内完成并以 `0:0` 退出。
三份 strict doctor 均通过，运行审计证明 bundle、runtime 和 work 分别来自
`/scratch/terry/CrossParGen-2010213.jG6P7I/{crosspargen-slurm-bundle,runtime,work}`，而不是
共享 `/store`；结果和审计完整回传至持久 job directory，stderr 为 0 字节。因为集群禁止
从 `w000` 直接 SSH 到 `v006`，又提交 CPU-only 清理探针 `2010214` 到同一节点；该作业
1 秒完成并明确报告上述 scratch 根目录不存在。由此真实验证了正常完成路径的本地运行、
回传和清理；错误与 `USR1` 取消路径则由执行生成 batch 脚本的 shell 集成测试覆盖。

用户询问该 Slurm bundle 是否专门用于二维膜。结论需要区分“软件载荷”和“默认生产合同”：
bundle 携带 CrossParGen main、QM 和 LAMMPS 三套环境以及完整包内运行代码，因此技术上不是
只含 dry2d 的裁剪包，也可承载 bulk3d、doctor、参数化后构建和其他不依赖未打包外部商业
程序的 CrossParGen 命令；但当前 `submit_crosspargen.slurm` 的 GPU/CPU/内存默认值、
`gromacs-gpu-dry2d` compute-node doctor、job 示例以及 w000/v006 实机验收都以二维膜生产为
基准。因此当前发布应称为“dry2d-first 的通用 CrossParGen bundle”：二维膜是已正式验证的
主用途，其他工作流使用同一 bundle 前仍需根据其资源和外部工具需求调整 Slurm 参数并做
对应 smoke。LigParGen/BOSS 和 ORCA 仍未随 bundle 分发；需要这些程序的在线参数化阶段不能
因为 bundle 可运行 dry2d 就视为已自动满足。

## 2026-09-29: 10 条 DP150 链的交联容量与 240 XLK 质量比

用户询问 10 条聚合度 150 的链能否连接 480 条交联剂，并进一步要求计算连接 240 条时主链
与交联剂的质量比，不计 Cl-。审查四套正式 `.cpgpkg` 后纠正了不能把 system361 的位点
模式套用于全系列的问题：每个 10-CU 重复单元的 branch indices 分别为 system091 的
0--8（9 类）、system181 的 1--8（8 类）、system271 的 2--8（7 类）和 system361 的
3--8（6 类）。因此每条 DP150 链的原始化学候选位点分别为 135、120、105、90，总化学
端点容量分别对应 675、600、525、450 条双端交联剂；只按原始位点数时，480 对前三套不
超容量，但对 system361 已超容量。

正式 dry2d selector 还有更严格的硬约束。`min_sequence_separation=3`，每 30-CU sequence
bin 最多 7 个端点，并要求 10 条链端点数完全相等。system091/181/271 每链最多 35 个端点，
所以全体系 selector 组合上限为 175 条交联；system361 受其 3--8 位点排列与间隔约束，
每链最多 30 个端点，上限为 150 条。距离候选、墙面可行性和链对约束还可能使实际可达值
更低。故 `--crosslinks 480` 对四套体系都不可能；`--crosslinks 240` 需要每链 48 个端点，
也超过当前 selector 上限。已正式验证的 120 条仍是当前生产基线。

质量计算采用 `.cpgpkg` 中显式含氢的 `uncrosslinked_chain_source/chain.pdb` 原子组成，并用
GROMACS 力场质量 C=12.011、H=1.008、N=14.007、O=15.999、S=32.067。模型实际插入的
XLK residue 为 C16H32O9，单个质量 368.423 Da；240 个总质量 88,421.52 Da，不包括 Cl-。
10 条主链质量及“主链:XLK”假想质量比分别为：system091 157,581.96 Da、1.7822:1；
system181 180,111.81 Da、2.0370:1；system271 202,641.66 Da、2.2918:1；system361
225,171.51 Da、2.5466:1。对应 XLK 在“主链+XLK”中的质量分数分别为 35.943%、32.928%、
30.379%、28.196%。这些是模拟成网后有机 XLK fragment 的组成比；若用户需要实验投料比，
还必须按真实交联剂前体（含离去基团）的实验分子量另算，不能把端口化 product fragment
直接当作瓶装试剂的分子量。

## 2026-09-29: 30 条交联剂能否连通 10 条链

用户进一步询问把 120 条交联剂降到 30 条后，是否仍足以把 10 条 DP150 链连接成一个单一
连通分量。需要区分图论容量、当前 selector 的硬约束和具体坐标上的可解性。把 10 条聚合物
链视作 10 个顶点、每条双端 XLK 视作一条链间边，单纯形成连通图理论上只需至少 9 条边；
30 条边明显超过该下限。若 30 条边形成连通图，其独立回路数为 `30 - 10 + 1 = 21`，因而
不是仅靠一棵脆弱生成树维持连通。

当前 `v5_balanced_selector` 对 10 链、30 条交联会把 60 个端点严格均分为每链 6 个。默认
`min_pair_coverage=40` 会按可达规模收缩为 30，默认 `min_partner_degree=7` 会收缩为 6。
因为总共只有 30 条边而又要求覆盖 30 个不同链对，任何通过 selector 硬门槛的方案都必须
让每条边对应不同链对；同时每条链必须连接 6 条不同伙伴链。10 顶点图若最小度为 6，不可能
分裂成两个连通分量，因此 selector accepted 的 30-XLK 方案在链级图上必然连通。后续
`audit_network_connectivity()` 还会排除游离 Cl-，并以 `expected_component_count=1` 对最终
原子拓扑再次执行硬验收；不连通的成品不能通过正式 final QC。

因此，对于“所有 10 条链是否成为一个共价连通网络”这一目标，30 条 XLK 在当前规则下是
足够的，前提是 selector 确实找到 accepted 解且后续交联和拓扑门槛全部通过。不过这不是对
每个具体退火构型的事前保证：候选边还需同时满足距离、端点唯一性、序列间隔、branch 配额、
xy/z 分布、墙面和模板放置等条件；30 条边必须覆盖 30 个不同链对、每链恰有 6 个伙伴，可能
比一般的“任意连通”要求更难。应分别在 system091/181/271/361 的实际结构上运行 selector
验证，不能只凭边数宣布可构建。

还需避免把“单一连通分量”等同于“所需膜性能已经足够”。相较当前 120 XLK（每链 24 个
端点），30 XLK 只有每链 6 个端点，交联密度下降 75%；虽然链图仍有 21 个独立回路，但网孔、
力学稳定性、溶胀、缺陷容忍度及长期退火后的膜性质都会显著不同，需要后续模拟和科学判据
验证。结论是：30 条可作为低交联度连通网络试验值，但不能未经验证直接替代 120 条正式
生产基线。

## 2026-09-29: 固定 10 条 DP150 链时的交联量等差序列

用户希望固定聚合度 150 和链数 10，以 `80, 120, 160, 200` 条 XLK 构造四级等差交联量。
等差取点本身适合比较交联密度效应，但该序列不能在当前四套 chemistry system 和现有 selector
硬约束下原样共用。由于 selector 要求端点在 10 条链间完全等分，这四个取值分别要求每链
使用 16、24、32、40 个端点。已审计的组合上限是 system091/181/271 每链 35 个端点
（全体系 175 XLK），system361 每链 30 个端点（全体系 150 XLK），且实际距离和墙面几何
还可能进一步降低可达值。

因此 80 和 120 对四套体系均处于当前约束范围；160 对 system091/181/271 仅是理论上可能、
仍需实际 selector 验证，但对 system361 必然超限；200 对四套体系均必然超限。增加候选数、
随机种子或迭代时间不能突破这些组合硬上限。若四套体系必须采用完全相同的四级等差序列，
保守且保留当前 120 基线的方案是 `30, 60, 90, 120`；若希望集中研究较高交联区间，可采用
`60, 80, 100, 120`。`60, 90, 120, 150` 虽也是等差序列，但 150 已等于 system361 的
理论组合上限，几何上很可能无解，不应在 selector 实测前作为正式共同设计点。

若科学问题必须覆盖到 160 或 200 XLK，就不再只是改变交联剂数量：需要明确放宽
`min_sequence_separation`、每个 sequence bin 的端点上限或可反应 branch 定义，并重新评估
局部位阻、模板放置、力场几何和不同 chemistry system 之间的可比性。这会改变实验合同，
不能把 selector 的失败简单视作计算性能问题。当前建议是先保持硬门槛，用共同可行序列做
交联密度研究；80/120/160/200 只能用于单独确认可行的体系，且 200 仍需重新定义约束。

## 2026-09-29: 端点 sequence separation 的下限与含义

用户询问放宽端点序列间隔是否存在下限。当前 dry2d 和 bulk3d selector 的正式默认值均为
`min_sequence_separation=3`，并且 dry2d 主流程在 `membrane_builder.py` 中构造
`V5SelectorConfig` 时沿用该默认值，尚未把它暴露为顶层 CLI 参数。实现比较的是同一条链上
两个已选端点的零基 `sequence_index` 之差；约束为差值必须大于等于该参数。因此值 3 表示
可以选择 CU 10 和 CU 13，但不能同时选择 10/11 或 10/12；两端点之间至少有两个未选 CU。

数值上，最小有意义值是 1：端点唯一性已经禁止同一反应位点被重复使用，值 1 允许相邻 CU
同时反应，等价于不施加额外的沿链间隔。值 2 表示端点之间至少留一个未选 CU。值 0 在当前
实现中可能因端点唯一性而表现得近似于 1，但语义不清且不应作为生产设置；若未来公开该参数，
应显式验证 `min_sequence_separation >= 1`。从科学验证角度，当前可信下限仍是已经用于正式
120-XLK 流程的 3，而不是代码能够接受的 1。降低该值会增加同一链局部相邻交联、位阻和
应变集中风险，必须重新经过模板放置、墙面、异常键/角、穿环、LAMMPS/GROMACS 清理以及
最终膜性质验证。

对拟议交联量的直接影响是：system361 在值 3 下每链最多 30 个端点；降到 2 后，仅从间隔
角度每链可超过 32，但现有每 30-CU bin 最多 7 个端点的门槛仍把全链共同上限限制在 35。
因此 `min_sequence_separation=2` 理论上足以解除 system361 对 160 XLK（每链 32 端点）的
组合阻塞，但是否有满足距离、链对、branch 和墙面条件的实际解仍未知。200 XLK 要求每链
40 个端点，即使把间隔降到 2，仍超过 35 的 sequence-bin 上限；还必须把每 bin 上限至少
提高到 8，并重新定义和验证整个 selector 合同。不能只改一个间隔参数就宣称 200 可行。

## 2026-09-29: 150 XLK 作为四套体系的共同上限点

用户询问固定 10 条 DP150 链时，150 条 XLK 是否可行。150 条对应 300 个反应端点；在当前
完全均分合同下，每条链恰好使用 30 个端点。该值低于 system091/181/271 每链 35 个端点的
组合上限，并恰好等于 system361 每链 30 个端点的组合上限。因此 150 对四套体系都没有
违反现有 `min_sequence_separation=3` 和 sequence-bin 占用硬门槛，是四套体系共同的理论
最高交联量。

system361 的离散序列约束本身存在满足 30 端点及六类 branch 均分的构造，例如在各 10-CU
区段中选择相隔 3 的两个 branch，并在 `(3,6)`、`(4,7)`、`(5,8)` 三组间轮换，可令六类
branch 各使用 5 次，同时每个 30-CU bin 使用 6 个端点，不超过上限 7。这说明 150 不是单纯
由粗略上界得到的明显组合矛盾。150 条边下，默认链对覆盖、伙伴数和每链配额在图论上也
有可达空间。

不过 system361 在 150 时没有任何端点容量余量，实际 attachment-atom 坐标仍须满足链间
距离、墙面安全、XLK 模板放置、链对覆盖和空间均匀性；其中任何一项都可能使给定退火构型
无解。因此应将 150 定义为“selector 待验证的共同理论上限”，而不是当前已经验证的生产点。
若希望使用四级等差序列并保留正式 120 基线，推荐 `60, 90, 120, 150`；先对每套实际 relaxed
GRO 执行 selector 可行性验证，再决定是否投入完整交联、清理和 11 ns 退火。失败时应首先
报告真实候选/约束阻塞项，不能自动放宽科学硬门槛。

## 2026-09-29: 采用 80/100/120/140 的保守交联量序列

用户决定不使用触及 system361 理论上限的 150 XLK，改用 `140, 120, 100, 80`。该设计是
公差 20 的四级等差序列；为便于参数矩阵、目录命名和结果作图，建议统一按升序表示为
`80, 100, 120, 140`，运行顺序不影响科学含义。对应 10 条链完全均分后的每链端点数依次为
16、20、24、28，均低于 system361 的每链 30 个端点上限，也低于其余三套体系的 35 个
端点上限。最高点 140 相比 system361 上限仍保留每链 2 个端点的组合余量，明显比 150
作为共同上限更稳妥。

该序列保留已正式验证的 120 基线，并在其两侧设置 80/100 和 140，可在不改变现有
`min_sequence_separation=3`、每 sequence bin 上限 7 及其他 selector 科学硬门槛的前提下
研究交联密度。四个数均为 5 的倍数，所以 `2 * crosslinks / 10` 是整数，满足每链端点完全
等分合同。组合容量可行仍不等于任意实际 relaxed GRO 必然可解；80、100 和 140 是新增条件，
正式计算前仍应分别对 system091/181/271/361 执行 selector 可行性检查，失败时保留硬门槛
并报告具体距离、墙面、branch、链对或空间均匀性阻塞项。

## 2026-09-29: 确认四套可重复制膜的迁移包仍在共享盘

用户询问此前整理的可用于制膜的文件。现场重新定位确认，四套目录及其压缩归档仍位于
`/scratch/shared/terry/work/membrane_project/membrane_simulation/Crosslink_everything/`：
`system091_crosspargen_dry2d_transfer_20260924`、`system181_...`、`system271_...` 和
`system361_...`，每套同时有同名 `.tar.gz`。四个目录内的正式不可变输入分别为
`PYRIDINE_091_LIGPARGEN_RESP.cpgpkg`、`PYRIDINE_181_LIGPARGEN_RESP.cpgpkg`、
`PYRIDINE_271_LIGPARGEN_RESP.cpgpkg` 和 `PYRIDINE_361_LIGPARGEN_RESP.cpgpkg`。

`.cpgpkg` 是当前 CrossParGen 直接用于重复 dry2d/bulk3d 构建的核心交付物，包含经过哈希
固定的化学输入、LigParGen-full/BOSS 力场、RESP 电荷、残基状态、PolyConf 单链模板和
provenance，不需要重跑 LigParGen、BOSS 或 QM。外层 transfer 目录是便于人工检查和跨机器
传输的展开交付包，还包含 `chemistry_package/`、独立 force-field 副本、README、逐文件
`SHA256SUMS`、参数化/coverage/topology probe 审计以及 `run_system*_dry2d.sh` 示例。
压缩包用于搬运整个交付目录；在新版 CrossParGen 中只启动构建时，应优先把对应 `.cpgpkg`
作为 `--chemistry-package` 输入，并由新命令显式给出链数、DP、交联量和目标几何，避免沿用
2026-09-24 示例脚本中固定的 120-XLK 参数。

## 2026-09-29: 旧四套 `.cpgpkg` 在当前 CrossParGen 中的可用性复核

用户转述非共享服务器对旧包的审计并询问现在是否仍会出问题。针对共享盘上实际四个归档，
在当前 `dcdea88` 代码上重新执行 `crosspargen package-validate`。system091、181、271、361
全部 `accepted=True`，manifest 的 atom typing、RESP production、bonded coverage、source
isolation 和 PolyConf topology probe 五项 gate 均为 true；归档内容/尺寸/SHA256/package ID
完整。每包只报告相同三条 warning：旧顶层 `box_nm`、旧顶层 packing settings 以及 chain
source 尚非 `crosspargen.uncrosslinked_chain_source/v2`。这三项均属于已识别的旧元数据，
不是力场或化学验收失败。

代码路径复核确认，dry2d 未显式传 `--box-nm` 时，`initial_packing_box_preflight()` 按当前
chain PDB 原子数、链数、可用 z 高度、目标原子密度和分子包络重新计算 xy；旧 source contract
盒子只写入 `source_contract_box`，同时明确记录 `source_contract_box_ignored=true` 和
`source_contract_box_used=false`。因此 system271 的历史 15.12 nm bulk3d 盒不会再成为新的
dry2d xy 默认值。四个归档都不含 `target_system.json`，所以链数、DP、交联量和目标几何仍
是运行输入；同一归档可分别用于 80/100/120/140 XLK，不会因旧 120-XLK 示例而触发 target
contract 冲突。bulk3d 则继续要求显式 `--box-nm`，也不会静默继承旧 source box。

四套展开 `chemistry_package` 的化学、RESP charge table、RTP、ffnonbonded、ffbonded、模型数
和 PolyConf 模板数继续通过已提交回归答案。`tests/test_portable_package.py` 与
`tests/test_polyconf_dry_builder.py` 共 `32 passed`，覆盖实际四体系回归、旧盒分类、动态装箱
和不可变归档消费。由此可判定：在当前版本或后续包含这些保护的版本上，旧归档的已知
metadata 缺陷不会重现此前装箱问题；任何 80/100/140 selector 无解仍应归因于相应实际几何
和硬约束，而不能自动归因于旧 `box_nm`。

还需保留两个兼容性边界。第一，这些旧包不得交给不含 legacy-box 修复的旧 CrossParGen。
第二，归档内仍有早期 `parameter_readiness_audit.json`，其 `production_ready=false` 和
`bonded_parameter_completeness=not_established` 与最终状态不一致；当前运行不以该旧文件为
验收依据，而以 manifest gates、RESP/coverage/topology-probe 审计和运行期 coverage gate
为准，所以它不会阻塞制膜，但会误导人工 provenance 阅读。用户转述的绝对路径
`rtp_forcefield_reuse_audit.json` 存在于外层展开包；实测四个 `.cpgpkg` 不含该成员，因为
exporter 会主动排除这种临时 staging 审计。

为验证迁移能力，四套展开源又在 `/tmp` 非破坏性重导出并重新校验，全部
`accepted=True, warnings=0`。新归档把历史盒子移入 `box_provenance.legacy_box_nm`、设置
`usable_as_build_default=false`，并把旧 packing 参数移入 `legacy_packing_context`；原始归档
未被修改。不过当前重导出仍原样携带陈旧 `parameter_readiness_audit.json`，所以“warnings=0”
只表示 chain-source portability 已清理，不等于所有历史审计语义都已迁移。当前结论是：
旧包配合最新版代码可安全投入构建；若要制作完全自解释的新一代正式归档，应先统一最终
readiness provenance，再以新文件名重导出，不能覆盖原 immutable package 后宣称 package ID
未变化。

## 2026-09-29: 核实 GROMACS `W` 墙类型不属于 `.cpgpkg` 化学缺陷

用户转述非共享服务器关于历史 `W` 原子类型故障的解释并要求核实。当前源码和四个实际
归档支持其核心结论：`W` 是 GROMACS dry2d 平面 12-6 墙使用的非分子伪 atomtype，不会分配
给膜、XLK 或 Cl 原子，不属于 LigParGen-full/RESP 应参数化的真实化学力场。四个现存
`PYRIDINE_*_LIGPARGEN_RESP.cpgpkg` 的 force-field `ffnonbonded.itp` 中均有 0 个 `W` 定义，
归档也均不含 `crosspargen_wall_atomtypes.itp` 或旧 `xpoly_wall_atomtypes.itp`；这是预期的
几何无关 package 边界，而不是缺参证据。

当前运行期合同定义于 `crosspargen/gromacs_wall.py`，policy 为
`crosspargen_gromacs_dry2d_wall_v1`。dry2d 需要墙时动态写入
`crosspargen_wall_atomtypes.itp`，其中 `W W 0.0 0.0 A 0.3190 0.6500` 分别使用
sigma 0.3190 nm 和 epsilon 0.6500 kJ/mol；它明确不同于临时 LAMMPS WCA cleanup 墙。
include 被幂等地置于最后一个 `forcefield.itp` include 之后、第一个 `[ moleculetype ]`
之前。递归 preflight 要求 W 恰好定义一次、参数完全匹配、所有 include 存在；缺失、重复、
冲突或顺序错误均 fail closed。旧 `xpoly_wall_atomtypes.itp` 可确定性迁移。cleanup、first-dry、
make_dry、formal/adaptive annealing 相关路径均通过 provision/preflight 或携带已验证的完整
staged topology 使用该合同；xyz bulk3d 的 `nwall=0` 路径不生成或要求 W。

需要修正转述中的两处历史精度。第一，`Specified wall atom type W is not defined` 或
`missing_atomtypes=[W]` 才是墙 overlay 生命周期缺陷；后来出现的
`missing_atomtypes=none ... missing_includes=1` 是递归 closure 发现 `posre.itp` 等本地依赖
未发布，属于 topology bundle 缺失，不能也归为 W 缺失。第二，统一墙合同的主要修复提交是
`48fd43c`（Fix dry2d GROMACS wall topology lifecycle）；完整 pdb2gmx include closure/
`posre.itp` 发布是 `ad4862e`（Publish complete GROMACS topology bundles）；`c902308` 又加固
最终 bundle 和周期 uniformity QC。当前主线已包含全部修复。

专项回归 `tests/test_gromacs_wall_contract.py`、`tests/test_gromacs_topology_bundle.py` 和
`tests/test_cleanup_engine.py` 共 `33 passed`，覆盖唯一/有序 provision、冲突和缺失硬失败、
legacy 名称迁移、递归 include、bundle materialization 以及 bulk3d 无墙行为。由此确认：
不能因 `.cpgpkg` 未含 W 判断其 LigParGen/RESP 力场不完整；历史 W 故障是 CrossParGen
dry2d runtime topology staging/lifecycle 缺陷，当前版本已修复。把 W 永久写入四套通用
chemistry package 反而会污染 dry2d/bulk3d 的职责边界。

## 2026-09-29: 四套旧 `.cpgpkg` 可作为后续制膜输入

用户在 legacy-box、陈旧 provenance 和 GROMACS W 墙类型核实后确认这些 package 是否可以
继续用于制膜。结论是可以：四个 `PYRIDINE_091/181/271/361_LIGPARGEN_RESP.cpgpkg` 可作为
后续 10 链、DP150、80/100/120/140 XLK dry2d 构建的不可变化学输入，不需要重新运行
LigParGen、BOSS 或 RESP。已验证的前提是消费端使用当前主线或后续包含动态装箱、统一墙合同、
完整 topology bundle、counterion/selector 和 portable uniformity-QC 修复的版本，并先运行
`package-validate`；旧版 CrossParGen 不在支持范围内。

生产组织应为四个 chemistry system 与四个交联量建立 16 个独立 run-dir，命令显式给出
`--chains 10 --cus-per-chain 150 --crosslinks 80|100|120|140 --box-height-nm 10`，不要直接
沿用固定 120 XLK 的旧示例脚本，也不要在没有科学意图时显式传历史 xy `--box-nm`。同一个
`.cpgpkg` 可以被多个 run-dir 只读复用。package 可用只证明化学/力场和构建输入完整，不保证
每个实际 relaxed geometry 的 selector 都有解；尤其高交联点若被距离、墙面、branch、链对
或均匀性硬门槛拒绝，应作为该候选的科学/几何结果处理，不能归因于 W 缺失或旧 source box，
也不能自动放宽门槛。

## 2026-09-29: 将四套 `.cpgpkg` 布置到交联度研究目录

用户指定后续 80/100 XLK 工作位于
`/scratch/shared/terry/work/membrane_project/membrane_simulation/Different_Degree_of_Crosslinking`，
其中已有 `091/`、`181/`、`271/` 和 `361/` 四个体系目录。按用户要求，分别只复制对应的
不可变归档 `PYRIDINE_091/181/271/361_LIGPARGEN_RESP.cpgpkg`，没有复制固定 120 XLK 的旧
运行脚本、展开 chemistry package 或历史 run-dir，也没有创建或提交计算任务。

复制后逐项比较源和目标 SHA256，四套完全一致：091 为
`a2329194e779c86c45425e78439fb588743ac8f8312c0d68e5ddbe4a12d73e59`，181 为
`8f4a227762302b0d2be96cb0e0c92569debeaf5608944dc5e66c1d7b0525eb49`，271 为
`3246e4d0ef37972f9a616ab9310b6652181fc2e04923af3e9c8c742ba5d2eee4`，361 为
`cf701e409e398dbf11efd31f86c643b5c8cb3173c5a98f94bb660ae81af5f78e`。在目标路径再次运行
`crosspargen package-validate`，四包均 `accepted=True`，package ID 与原包一致；仅保留已知
的三条 legacy chain-source warning，当前 CrossParGen 会忽略旧盒长。后续任务目录和命令
布局等待用户进一步指定。

## 2026-09-29: 为四体系 80/100 XLK dry2d 准备 w000 Slurm 任务

用户指定先开展 system091、181、271 和 361 的 80 与 100 条交联剂二维膜构建。在共享研究
目录 `Different_Degree_of_Crosslinking/<system>/<crosslinks>/` 中为八个条件分别部署
`job_command.sh`、`submit_from_w000.sh`、`README.md`，并把对应不可变
`PYRIDINE_<system>_LIGPARGEN_RESP.cpgpkg` 复制进每个任务目录。package 必须位于任务目录
内部，因为 Slurm wrapper 会把该目录作为一个整体暂存到计算节点本地 `/scratch`；依赖父目录
文件或跨目录符号链接会破坏节点本地执行和结果回传的自包含性。

每个 `job_command.sh` 先核对该体系 package 的固定 SHA256，再执行 `package-validate`，然后
以独立 `run/` 调用完整 `dry2d-build`。共同科学输入为 10 条链、每链 150 CU、10.0 nm 盒高、
单候选和 uniformity report-only；交联量按目录显式设为 80 或 100。正式阶段包括 topology、
cleanup、11 ns formal annealing 与 energy-saturation continuation，资源参数为 GROMACS
`1 rank x 12 OpenMP threads`、LAMMPS CPU fallback `12 MPI ranks x 1 thread`，GPU LAMMPS
尝试为 1 rank，acceleration 保持 `auto`。体系标签与 Slurm job name 同时包含 system 编号和
`xl80`/`xl100`，防止八个任务的审计与日志混淆。

每个 `submit_from_w000.sh` 固定使用已验证 release
`dist/server-releases/3b20388/crosspargen-slurm-bundle`，要求从 w000 的 `/store/users/terry/...`
视图提交，并请求 gpu partition、1 GPU、12 个物理 CPU、32 GiB 和 3 天 walltime。wrapper 会
把 bundle/runtime 与整个任务目录放入分配节点的本地 `/scratch`，在正常完成、工作流错误或
受控取消时把结果同步回原任务目录，并在同步成功后删除临时目录；同一提交脚本再次执行时，
CrossParGen 使用 `run/` 审计自动从最后一个安全阶段恢复。没有为这八个条件调用 `sbatch`。

部署后八个 shell 文件组合均通过 `bash -n`，脚本均为可执行权限。每个任务内 package 与
父目录源包 SHA256 完全一致；在 `xpoly-gpu` 环境中对四个不同 package 实际执行验证，全部
`accepted=True`。每包仅报告三条已知 legacy chain-source warning；当前 bundle 会忽略历史
顶层 `box_nm` 和 packing context，不会把 system271 的旧 15.12 nm 盒长用于新 dry2d
装箱。检查过程中发现四份 100-XLK README 的示例 `cd` 路径最初仍指向 `/80`，已在交付前
修正为各自 `/100` 并重新核对；实际作业脚本从一开始即使用 100 XLK，没有受到该文档错误
影响。

## 2026-09-29: 80/100 XLK 作业不固定 GPU 节点

用户明确要求 Slurm 提交脚本只指定 GPU partition，不指定具体计算节点。重新逐份检查
system091、181、271、361 的 80 和 100 XLK 共八个 `submit_from_w000.sh`，它们均只包含
`--partition=gpu`，不含 `--nodelist`、`--node`、`--constraint`、`--exclude` 或 `-w` 等节点
选择参数。因此脚本无需修改，提交后由 Slurm 在 GPU 分区内自动选择可用节点；w000 只作为
提交主机，不是被请求的计算节点。

## 2026-09-29: 091/80 与 091/100 首次 Slurm 运行的 LAMMPS 模式诊断

用户提交了 `2010271`（`cpg091_xl80`）和 `2010272`（`cpg091_xl100`）。Slurm 分别自动分配
v006 和 v007；两者均获得 12 CPU、32 GiB、1 GPU，`ReqNodeList` 与 `ExcNodeList` 为空，证明
partition-only 调度按设计工作。node-local bundle/runtime 安装、`auto-dry2d` doctor、
`gromacs-gpu-dry2d` doctor 和 `.cpgpkg` 验证均成功，stderr 为空。两个任务随后在运行期工具
兼容性预检处快速 fail closed，尚未执行初始装箱、LAMMPS 或 GROMACS；wrapper 已把审计和
`run/` 同步回持久目录，作业随后离开队列。用户又取消了当时其余所有排队任务，复查 terry
队列为空。

两份 `dry2d_completion_audit.json` 的共同 blocker 为
`lammps_auto_cpu_selection_requires_explicit_cpu_mode_or_cpu_only_executable`。bundle 中的 LAMMPS
没有已验证的 GPU soft/Kokkos style，所以 `auto` 选择 CPU；但该 `lmp` 本身链接 CUDA，bundle
又没有配置独立 CPU-only executable。CrossParGen 的安全合同禁止 `auto` 静默把这种 executable
当作 CPU fallback。正确配置是显式 `--lammps-acceleration cpu`：CPU probe 会清除
`CUDA_VISIBLE_DEVICES`、禁用 MPI CUDA support，使用无 GPU flags 的 12-rank CPU 路径，同时
GROMACS 仍独立使用 Slurm 分配的 GPU。没有放宽该安全门槛。

已将 system091、181、271、361 的 80/100 XLK 八份持久 `job_command.sh` 全部由 `auto` 改为
显式 `cpu`，保留 `--lammps-cpu-ranks 12` 和 affinity 审计；README 同步说明“GROMACS GPU、
LAMMPS 12-rank CPU”。八份脚本均通过 `bash -n` 和参数矩阵检查。091 的两个失败 `run/` 不需
删除：target fingerprint 只包含物理体系，不包含运行资源模式；下一次执行同一提交脚本可复用
已回传目录并从最早缺失阶段开始，且没有昂贵产物需要重算。没有自动重新提交任何作业。

代码层同时修复了 blocker 分类：只有 `auto` 选择 CUDA-linked CPU 路径时才报告上述 auto
安全错误；显式 CPU 的非零 help probe 现在报告
`lammps_cpu_help_probe_failed:returncode=<N>`，缺少基础 soft style 则报告
`lammps_cpu_soft_not_available`。Slurm bundle 内置 README、示例 job command 和正式文档不再
声称这种 bundle 可无条件使用 `auto` fallback，而是明确要求显式 CPU。新增回归覆盖该分类和
bundle guidance；LAMMPS acceleration、external-tools、cleanup audit、make-dry precleanup 与
Slurm bundle 相关测试共 `65 passed, 3 skipped`。随后完整测试集为
`581 passed, 8 skipped`，`compileall` 与 `git diff --check` 均通过。

## 2026-09-29: 按站点规定将制膜任务限制为 8 个物理核心

用户补充说明，导师规定 GPU 队列计算节点上的单个任务最多只能申请 8 个物理核心。已据此
统一修改 `Different_Degree_of_Crosslinking` 下 system091、181、271、361 的 80/100 XLK
共八套持久任务：Slurm 申请均为 `--cpus-per-task=8`，CrossParGen 参数均为
`--gromacs-ntomp 8 --lammps-cpu-ranks 8 --lammps-acceleration cpu`。GROMACS 使用
`1 thread-MPI rank x 8 OpenMP threads`，CPU LAMMPS 使用 `8 MPI ranks x 1 thread`；没有通过
超额订阅、逻辑线程或额外 Slurm task 绕过物理核上限。八套 shell 脚本均重新通过语法和参数
矩阵检查。此前申请 12 核的作业均已由用户取消，后续正式提交必须使用更新后的脚本和新 bundle。

用户随后提交的 system091/80 作业 `2010288` 使用修改前已提交的 12 核资源，在 v006 上通过
bundle doctor、package 验证和运行期兼容性预检，并成功完成 10 条链的初始 dry2d 装箱。作业在
首次 pre-anneal make-dry LAMMPS 启动前失败：Slurm 使用 `1 task x 12 cpus-per-task`，进程
affinity 中确有 12 个不同物理核心，但 Open MPI/PRRTE 只把一个 Slurm task 计为一个 slot，
所以 `mpirun -n 12` 以 `not enough slots` 退出；没有 LAMMPS rank 启动，也不是结构、力场、
墙模型或 LAMMPS 数值故障。wrapper 已将 `run/` 和审计同步回持久目录，初始装箱结果不应删除。

代码修复集中在公共 `lammps_mpi_affinity` 启动层。构造多 rank CPU LAMMPS 命令时，程序先按
现有逻辑从 `sched_getaffinity`/cpuset 选择并验证所请求数量的不同物理核心；只有验证通过后，
才以 `SLURMD_NODENAME`（非 Slurm 环境退回本机 hostname）向 Open MPI 显式声明
`host:ranks` 个本地 slots。该声明解决 `cpus-per-task` 与 Open MPI slot 计数不一致，不使用
`OVERSUBSCRIBE`，不会扩大 Slurm cpuset；现有 rank wrapper 仍逐 rank 执行 `sched_setaffinity`
并生成 `Cpus_allowed_list` 审计。计划中新增 `mpi_slot_contract`，记录 hostname 来源、声明的
slot 数和合同理由；非法 hostname/slot 语法直接失败。该公共路径同时覆盖 dry2d、bulk3d 和
实验性 multi-rank LAMMPS helper。

针对性回归更新了正式 cleanup、bulk3d fallback、真实 Open MPI wrapper 命令和单核坍缩场景，
并新增 `SLURMD_NODENAME` 优先及非法 host 拒绝测试；初步结果为 `48 passed, 4 skipped`。
后续仍需完成完整回归、制作包含该提交的新不可变 Slurm bundle，并用不超过 8 核的最小 MPI
smoke 验证后，才能重新提交正式 system091/80。旧 `3b20388` bundle 不含本修复，不能用于
这次续跑。

第一次真实 8-rank smoke `2010323` 随后证明，单独传递 `--host v006:8` 仍不足以覆盖
Open MPI 5/PRRTE 在 Slurm 管理环境中的 RAS slot 结果：CrossParGen 正确识别到分配内的 8 个
不同物理核心 `0,2,4,6,8,10,12,14`，但 mapper 在任何 rank 启动前仍以
`Out of resource` 退出，审计观察到 0 个 rank。该失败继续确认问题只是 MPI resource mapper，
不是 cpuset、膜结构或 LAMMPS。

第二次最小对照 smoke `2010325` 在相同 v006、`1 task x 8 cpus-per-task` 分配上，为 mpiexec
增加 `--mca ras ^slurm`，使已经通过物理核验证的显式 `v006:8` slots 成为映射来源。作业在
59 秒内 `COMPLETED 0:0`，两个 strict doctor 均通过；8 个 rank 的实际 CPU 分别为
`0,2,4,6,8,10,12,14`，每份记录的 `cpus_allowed` 和运行时 `live_cpus_allowed` 都恰好只含
对应单核，distinct CPU/physical-core 均为 8，stderr 为空，scratch 结果成功回传并清理。

据此把 Slurm RAS 排除正式限定在检测到 `SLURMD_NODENAME` 的单节点 CPU-MPI 路径；非 Slurm
主机仍使用默认 MPI resource discovery。程序仍先执行 cpuset/物理核数量验证，仍显式限制为
当前节点和请求 rank 数，仍不使用 `OVERSUBSCRIBE`，所以这不是用 mapper 选项掩盖资源不足。
`mpi_slot_contract` 新增 `slurm_ras_excluded`，测试覆盖 Slurm 与非 Slurm 两条命令构造路径。

正式修复提交为 `3f46600dcddaad5bd2d07aa23de5518b92e6eb86`（`Use validated local slots
for Slurm MPI`），已推送 GitHub。针对性测试为 `49 passed, 4 skipped`，完整测试为
`584 passed, 8 skipped`，compileall 和 diff whitespace 检查均通过。由该 clean commit 生成
最终归档 `dist/crosspargen-slurm-bundle-3f46600.tar`，大小 `2,551,091,200` 字节，SHA256 为
`88123a79b262352d42d7e937b6f18d007cb9a23843048b20ba4bf96c9e5727c8`；manifest 中完整 commit
匹配且 `tracked_worktree_dirty=false`。共享不可变发布目录为
`dist/server-releases/3f46600/crosspargen-slurm-bundle`，旧 `3b20388`、`5557ce6` 归档/release
均未覆盖，后者只作为首次 slot 诊断的中间版本保留。

最终 bundle 自身的无临时覆写 smoke 为作业 `2010335`：从 w000 提交到 GPU partition，由
Slurm 自动分配 v006，申请 1 GPU、8 CPU、4 GiB，59 秒后 `COMPLETED 0:0`。bundle/runtime/work
均在该作业的节点本地 `/scratch`，`auto-dry2d` 与 `gromacs-gpu-dry2d` strict doctor 全部
通过。正式公共 launcher 构造
`mpiexec --mca ras ^slurm --host v006:8 --bind-to none --map-by slot -n 8 ...`；审计记录
8/8 rank、8 个不同 CPU、8 个不同物理核心，每个 rank 的静态和 live allowed list 分别为
`[0] [2] [4] [6] [8] [10] [12] [14]`，stderr 为 0，结果正常回传且临时 scratch 被清理。

验证完成后，system091、181、271、361 的 80/100 XLK 八份 `submit_from_w000.sh` 全部从旧
`server-releases/3b20388` 切换到 `server-releases/3f46600`；091 的两份 README 取消命令同步
更新。八份任务继续严格使用 `--cpus-per-task=8`、`--gromacs-ntomp 8`、
`--lammps-cpu-ranks 8 --lammps-acceleration cpu`，只指定 `--partition=gpu` 而不固定节点。
system091/80 的旧 `run/` 保留：其 10 链初始装箱已完成，新版本重复提交同一任务脚本时应由
CrossParGen 审计自动复用，并从首次未完成的 pre-anneal cleanup 继续。没有自动重新提交任何
正式制膜任务。

## 2026-09-29: 为什么 Slurm bundle 需要在节点本地解包

用户询问为何任务需要解包 bundle。这里解包的是用于部署运行环境的
`crosspargen-slurm-bundle-*.tar`，不是化学输入 `.cpgpkg`，也不是重新安装或修改 CrossParGen。
普通 tar 归档只是传输容器；归档内部的 Python 解释器、Conda 环境、动态库、GROMACS 和
LAMMPS 不能直接按正常文件路径执行。因此作业将单个大归档从共享 `/store` 复制到分配节点的
临时 `/scratch`，在那里展开并执行。这样共享文件系统主要承担一次连续读取，正式计算期间的
解释器启动、Python import、动态库加载和工具调用均走节点本地文件系统，避免大量 NFS 小文件
和 metadata 访问。任务正常结束、失败或被取消时，wrapper 会先把运行结果同步回提交目录，
再删除该作业的临时目录；bundle 的不可变共享发布副本不会被覆盖。若未来采用 Apptainer 或
SquashFS 等可直接挂载的镜像格式，可以不做传统 tar 解包，但当前 tar bundle 必须展开后使用。

## 2026-09-29: Slurm 部署方式的取舍

用户询问 bundle 是否仍是最佳方案。对当前集群而言，版本固定的不可变 bundle 是现阶段最稳妥
的生产选择：计算节点不必逐台安装软件，CrossParGen、Python、GROMACS、LAMMPS 和依赖版本
保持一致；作业可在任意 GPU 节点取得相同运行环境；环境进入节点本地 `/scratch` 后，正式计算
不会持续依赖共享 `/store` 的小文件访问；归档 SHA256 和 manifest 也便于复现与审计。代价是
当前归档约 2.55 GB，每个作业都复制和展开会增加启动时间及临时空间消耗。

因此近期正式制膜继续使用已验证 bundle。若站点允许，长期更优方案是将同一受测环境制作为
Apptainer/SIF 或 SquashFS 镜像，在节点本地缓存后直接挂载；次优改进是在每个节点建立按 bundle
SHA256 命名、带文件锁的持久缓存，使同一版本只解包一次。直接从 NFS 上运行完整 Conda 环境，
或要求在每个计算节点手工安装，均不适合作为当前生产默认方案。

## 2026-09-29: 作业 2010339 暴露的初始装箱续跑路径迁移缺口

用户使用正式 `3f46600` bundle 重新提交 system091/80，作业号为 `2010339`。bundle 安装、两个
strict doctor 和 `.cpgpkg` 验证均通过，但任务约 71 秒后在 first-dry 计划生成前退出，错误为
`Accepted uncrosslinked build does not provide an existing PDB`。持久 run-dir 中标准位置的
`uncrosslinked_dry_membrane.pdb/.gro` 实际存在且哈希正确；问题是从作业 `2010288` 回传的
`uncrosslinked_dry_build_audit.json` 仍记录该旧作业节点临时 `/scratch` 下的绝对路径。装箱复用
逻辑验证了当前标准位置文件，却直接返回保留旧路径的 audit，下一阶段随后按旧路径查找 PDB。
这不是 bundle 解包故障，也不是膜装箱、力场或 MPI 故障。

修复在 `build_uncrosslinked_dry_membrane()` 已完成产物复用边界内实施：只有配置兼容、当前标准
PDB/GRO 存在，且旧审计中记录的 SHA256 与当前文件匹配时，才把 PDB、GRO、chain source、
preflight 和 residue inventory 等运行期路径重定位到当前 package 的标准位置。迁移写入
`resume_path_migration`，保留旧路径、当前路径、迁移原因和哈希验证状态，并将阶段标记为
`migrated_valid`。程序不会在其他目录搜索同名文件，不会跳过哈希验证，也不会重做已经接受的
10 链装箱。回归测试模拟旧 `/scratch/old-job/...` audit，验证路径迁移后下一阶段可直接生成
first-relaxation plan；相关 dry2d resume、PolyConf builder 和 first-dry 测试为 `54 passed`。

因此当前 `3f46600` bundle 仍不能重新提交正式任务。需要先完成全量回归、提交代码、生成新的
不可变 bundle、验证 bundle 内容并将八套提交脚本切换到新 release；之后用户才能用同一
system091/80 脚本续跑，且已有装箱结果应被自动复用。

上述修复随后完成全部验收并提交为
`c48dd8966f6b936037300201e51a8ca562bbf91b`（`Rebase packed membrane paths during
resume`），已推送 GitHub。针对性测试为 `54 passed`，完整测试为
`584 passed, 8 skipped`，compileall 与 `git diff --check` 均通过。由该 clean commit 生成
`dist/crosspargen-slurm-bundle-c48dd89.tar`，大小 `2,551,091,200` 字节，SHA256 为
`8b64f2c24fb60c8a2edcc2e61d5ff18c212e539a6a6ba2bc9f5eabae8467c680`；manifest 中完整
commit 匹配且 `tracked_worktree_dirty=false`。不可变共享发布目录为
`dist/server-releases/c48dd89/crosspargen-slurm-bundle`，发布副本中的
`dry2d_integrated.py` 已直接核对包含 `resume_path_migration` 修复。

新 bundle 的最小 Slurm 验证为作业 `2010362`：由 w000 提交到 GPU partition，Slurm 分配
v006、8 个 CPU 和 1 张 GPU；任务在 1 分钟后 `COMPLETED 0:0`。节点本地 bundle/runtime
安装通过，`auto-dry2d`、`gromacs-gpu-dry2d` 和作业自身的 `auto-dry2d` strict doctor 均为
`success=True`。8-rank 审计为 `accepted=True`，rank 分别绑定 CPU
`0,2,4,6,8,10,12,14`，静态和运行时 allowed list 均为对应单核，stderr 为空，结果成功同步
回共享目录。八套 system091/181/271/361 的 80/100 提交脚本现均指向 `c48dd89` release，
资源和科学参数保持 8 核限制及原设置不变。system091/80 现在可以用原脚本重新提交；程序应
迁移 `2010288` 留下的旧 scratch 路径并复用既有 10 链装箱，而不是重新装箱。

## 2026-09-29: system091/80 作业 2010366 启动检查与旧错误解释

用户用 `c48dd89` release 重新提交 system091/80，作业号为 `2010366`。任务由 Slurm 分配到
v006，申请 8 个 CPU；节点本地 bundle 安装及三个环境归档校验通过，`auto-dry2d` 和
`gromacs-gpu-dry2d` strict doctor 均通过，`.cpgpkg` 验证为 `accepted=True`。包验证输出的三个
warning 均属于已知旧 chain-source schema/历史装箱元数据，新版会忽略旧盒长，不是运行错误。
任务运行时间已经超过旧作业约 71 秒出现 PDB 错误的边界，主作业和 batch step 仍为 RUNNING、
`ExitCode=0:0`，stderr 为空，说明新版已越过旧绝对路径故障点。一次由检查操作创建的附加
`2010366.0` Slurm step 被取消，不是生产 batch 任务失败，也未取消主任务。

再次向用户说明旧错误链：`2010288` 在其节点本地 `/scratch` 成功生成 10 链 PDB/GRO，wrapper
也把文件正确同步回持久 run-dir，但旧 audit 内仍保留已清理临时目录的绝对路径；`2010339`
先在标准位置验证了产物，却把带旧路径的 audit 返回给 first-dry 阶段，后者按已不存在的旧
路径打开 PDB，因而报 `Accepted uncrosslinked build does not provide an existing PDB`。
这不是结构、力场、MPI、bundle 解包或数据丢失。`c48dd89` 仅在标准位置产物通过配置和 SHA256
验证后重定位 audit 路径，因此既能安全复用装箱，也不会误用任意同名文件。

用户进一步确认新版是否能动态找到新作业的 `/scratch` 临时目录。准确行为不是扫描或搜索
`/scratch`：Slurm wrapper 为每个作业创建唯一目录，把持久 job directory 暂存到其中的
`work/`，并从该明确工作目录启动 CrossParGen。CrossParGen 通过当前 `package_dir.resolve()`
构造标准 PDB/GRO 和 chain-source 路径；若旧 audit 仍指向前一次作业目录，则先验证当前标准
文件存在、配置一致且记录的 SHA256 匹配，再把 audit 路径迁移为当前作业路径。因而每次提交
都会自然使用该次作业的 `/scratch/.../work/run/package/...`，同时不会遍历其他作业目录或凭
文件名猜测来源。最终结果仍由 wrapper 同步回固定的持久 run-dir。

用户再次询问作业 `2010366` 状态。检查时主作业与 batch step 在 v006 上持续 RUNNING，已运行
约 7 分 19 秒，分配 8 个 CPU，Slurm 显示 `ExitCode=0:0`；stdout 已确认 bundle 安装、两个
strict doctor 和 `.cpgpkg` 验证通过，stderr 仍为空。任务明显已越过旧作业约 71 秒触发的
PDB 绝对路径失败边界。科学子阶段文件当前位于该作业节点本地 scratch，wrapper 只在结束、
失败或收到终止信号时同步完整工作目录；主 Python 输出也可能缓冲，因此仅凭共享 stdout 不能
进一步断言正在 LAMMPS 还是相邻准备阶段。当前没有失败、死锁或资源配置异常的证据。此前
显示的 `2010366.0 CANCELLED` 仍只是检查操作创建的附加 step，生产主作业不受影响。

## 2026-09-29: 作业 2010366 的 LAMMPS 成功与系统命名力场 QC 缺口

作业 `2010366` 最终运行 9 分 01 秒后以状态 1 退出，wrapper 正常把节点 scratch 结果同步回
持久目录。正式 pre-anneal LAMMPS 已实际运行并成功：200000 步、8 MPI ranks、每 rank 绑定
不同物理核心 `0,2,4,6,8,10,12,14`，launcher returncode 0，engine health 通过，Lost atoms、
missing bond atoms、非数值错误和 LAMMPS error 均为 0，总 LAMMPS wall time 约 6 分 13 秒。
因此本轮尚未进入 GROMACS mdrun；失败位于 LAMMPS 后局部几何修复的键长 QC。

真实 topology bundle 正确发布了
`PYRIDINE_091_LIGPARGEN_FULL.ff/{forcefield,ffnonbonded,ffbonded}.itp`，topol.top 也正确 include
该系统命名 force field。旧 cleanup runtime 的 `bond_length_param_qc.py` 及若干关联修复脚本却
仍把默认参数写死为 `10Q5.ff/ffnonbonded.itp` 和 `10Q5.ff/ffbonded.itp`，导致 QC 在不存在的
历史目录处报 FileNotFoundError。这不是 topology bundle 缺文件，也不是 LAMMPS 或结构失败。

修复新增统一 `resolve_forcefield_parameter_paths()`：显式同时提供两个参数时严格验证；未提供时
只解析当前 topology 声明的 `.../forcefield.itp` include，并要求该目录内两个参数文件完整；
多个完整 force field 会因歧义硬失败，不扫描任意目录，也不创建 `10Q5.ff` 兼容别名。键长、
键角、bond/angle relief、combined relax、rigid endpoint repair、topology soft relax、local
bonded repair 和 LAMMPS prepare 均改为共用该解析器。QC summary 记录最终解析路径。

新增真实 subprocess 回归在仅含 `PYRIDINE_091_LIGPARGEN_FULL.ff`、没有 `10Q5.ff` 的临时
工作区执行键长和键角 QC，二者均成功并记录系统命名参数路径；同时测试半套显式 override
硬失败。针对性测试 `36 passed`，完整测试 `586 passed, 8 skipped`。`2010366` 的
`make_dry_precleanup_audit.json` 已记录 success、输入/输出哈希、拓扑语义、200000 步和墙模型；
下一版本续跑应复用该 LAMMPS 输出，直接重新执行失败的几何修复/QC。

## 2026-09-29: Slurm 用户界面收敛与审计相对路径

用户指出，不应要求普通用户根据“共享机械盘加本地 scratch”或“全本地 SSD”两种服务器架构
选择 Slurm staging 模式。先前考虑的 `auto/node-scratch/in-place` 多模式接口虽然技术上可行，
但把部署实现细节泄漏成了用户概念，会增加提交任务时的判断负担。这轮目标模式因此明确增加
一条简洁性约束：所有集群和用户命令只呈现一种事务性私有工作区语义，不提供运行模式选项。

统一流程为：Slurm wrapper 创建每作业唯一工作区，暂存 bundle、运行时和科学任务目录，在该
工作区执行全部命令，并在正常完成、命令失败、`HUP/INT/TERM/USR1` 时统一用 `rsync` 回传到
持久提交目录；只有回传成功后才删除临时工作区，回传失败则保留现场。工作区实际位置由脚本
按站点配置 `CROSSPARGEN_SCRATCH_ROOT`、`SLURM_TMPDIR`、可写 `/scratch/$USER`、`TMPDIR`/`/tmp`
顺序解析。这只是站点路径选择，不改变工作流模式，也无需用户回答服务器类型。退出时是否
`rsync`、信号处理和清理全部属于 Slurm wrapper，CrossParGen 科学主程序不承担这些职责。

用户同时指出作业间 `/scratch` 临时目录名称变化造成旧 PDB 路径失效，本质上可以通过保存
相对路径消除。该判断是正确的，并比长期维护绝对路径重定位更简洁。兼容旧审计时仍需利用
标准 package 位置与记录的 SHA256 做一次受信任迁移，但新写入的
`uncrosslinked_dry_build_audit.json` 对 package 内部 PDB、GRO、inventory、preflight 和 chain
source 文件统一保存相对于 `package_dir` 的路径；消费者明确以该 package 根解析，并拒绝相对
路径穿越。这样 run-dir 在共享盘、节点临时盘和下一次作业工作区之间移动时，路径关系保持不变。
真正位于 package 外部的输入仍保留绝对路径和 provenance。旧字段迁移后也写成相对路径，不再
把当前作业的一次性 `/scratch/CrossParGen-*` 前缀带入后续审计。

对应针对性测试覆盖成功、非零退出、`USR1`、站点工作区根、`SLURM_TMPDIR`、旧绝对路径迁移和
first-dry 相对路径消费，共 `25 passed`。本轮尚未发布新 bundle；必须在完整回归和 clean commit
之后生成新的不可变 release，现有 `d846812` bundle 只能视为中间产物。

扩大回归覆盖 PolyConf、first-dry、adaptive CLI 和 Slurm 后为 `72 passed`；最终完整测试为
`587 passed, 8 skipped`。`compileall`、生成脚本的 `bash -n` 和 `git diff --check` 均通过。

用户进一步用 GROMACS 举例明确架构边界：GROMACS 本身没有要求用户选择服务器存储架构的
选项，`/store` 到临时目录的暂存与回传完全由 Slurm 脚本处理；CrossParGen 也应遵循同样原则。
用户还要求在当前 bundle 问题完成后，继续审视主程序是否存在类似把内部状态暴露为用户选择的
累赘接口，但不在当前生产修复中无边界扩张改动范围。

统一工作区和 package-relative 装箱路径提交为
`00e47b0fe2cfd9352c47bc6a5002f8b995751325`（`Unify Slurm workspaces and portable resume
paths`）并推送 GitHub。由 clean commit 生成的 bundle 为
`dist/crosspargen-slurm-bundle-00e47b0.tar`，大小 `2,551,101,440` 字节，SHA256
`3fedd8044077fbf95156600a56f81c806feb6e1a08beb38ad3ed7c70d238ec83`；manifest 记录
`tracked_worktree_dirty=false`。不可变 release 位于
`dist/server-releases/00e47b0/crosspargen-slurm-bundle`，八套 80/100 提交脚本均切换到该目录，
旧 release 未覆盖。

最小 Slurm 验证作业 `2010401` 在 v006 用 8 CPU、1 GPU 于 59 秒完成，两个 strict doctor
通过，8 个 MPI rank 分别绑定 CPU `0,2,4,6,8,10,12,14`，结果成功回传，唯一私有工作区
`/scratch/terry/CrossParGen-2010401.gX4006` 随后删除。工作区审计明确记录
`transactional_private_workspace_v1`、工作区根来源和 `rsync_then_remove_workspace`。

随后 system091/80 续跑作业 `2010402` 在 12 分 09 秒后退出并安全回传。真实日志确认此前
系统命名 force field 修复生效：`bond_length_param_qc.py` 正常解析
`PYRIDINE_091_LIGPARGEN_FULL.ff`，`missing_params=0`，不再发生 `10Q5.ff` FileNotFoundError。
程序复用原 20 万步 formal precleanup 输出，从现有 `make_dry_soft_min_z_centered.gro` 继续局部
几何修复；本轮小型 InterMol/LAMMPS 将键长 fail 从 157 降为 0、最大偏差降至 `0.049480 Å`，
穿环为 0。

新失败发生在事务性几何检查点写入：旧实现只复制顶层 `topol.top` 到 iteration 目录，未复制
其相对 include closure，解析 `[ molecules ]` 时因此找不到 `Other_chain_A` 的
`[ moleculetype ]`。修复将 checkpoint contract 升级为 v3，复用统一
`materialize_topology_bundle()` 发布顶层 topology、`.itp`、`.ff` 和递归依赖，记录完整 bundle
SHA256，并在恢复时验证 include closure、顶层哈希、bundle 哈希、LAMMPS 语义哈希和 bond graph。
同时 `input.gro`、`output.gro`、`topology.top` 和 latest checkpoint 指针均改存 iteration-relative
路径，读取时绑定 iteration 根并拒绝路径穿越；函数返回值解析为当前绝对路径以保持调用者兼容。
损坏或缺 include 的检查点 fail closed 为不可复用，不再抛出未分类解析异常。

新增真实 include-closure 回归证明 checkpoint 会携带 `chain.itp`，跨目录读取路径正确，删除
依赖后检查点失效。针对性结果 `46 passed, 1 skipped`，完整结果
`588 passed, 8 skipped`；compileall 和 `git diff --check` 通过。作业 `2010402` 在 completed audit
原子写入前退出，因此其本轮局部修复属于未完成 iteration；下一版本允许只重做该局部轮次，
仍不得退回已完成的 20 万步 formal precleanup。

## 2026-09-30: 先稳定 bundle，再审计全局状态复杂度

用户要求继续审视 CrossParGen 是否还存在类似把内部部署状态暴露成用户选项、重复状态变量或
多余兼容分支的问题，但当前先集中处理 Slurm bundle 和真实 dry2d 生产链。范围决定是：不在
生产验证中途同时做无关的全项目接口重构；先证明统一事务工作区、相对审计路径、完整拓扑闭包
和退出回传在真实节点上能够连续工作，任务跑通后再单独建立全局简洁性清单并按风险分批处理。

bundle 专项复核确认，科学命令没有共享机械盘、节点 scratch 或全本地 SSD 的运行模式选项。
所有服务器都执行同一个生命周期：wrapper 自动选择可写临时根、创建唯一工作区、暂存 bundle
与任务、执行科学命令、退出时回传并在回传成功后删除。`CROSSPARGEN_WORK_JOB_DIR` 是当前通用
名称；`CROSSPARGEN_SCRATCH_JOB_DIR` 只作为旧提交脚本的内部兼容别名，不构成用户选项。另有
少量 `_xpoly_*` 内部变量命名可在生产链稳定后清理，但不值得为表面重命名打断当前不可变 bundle
验证。

完整拓扑检查点修复提交为 `c2985070713268a53ff91c2316bf4c088974ee73`
（`Publish complete geometry checkpoint topologies`）。对应不可变 bundle 为
`dist/crosspargen-slurm-bundle-c298507.tar`，大小 `2,551,101,440` 字节，SHA256
`7c0c2f98f9e996491471ad292511d23dd0ad27a7a2840b69e752ca4fdb11afda`；release 位于
`dist/server-releases/c298507/crosspargen-slurm-bundle`。八套 80/100 提交脚本已经统一指向
该 release。

system091/80 作业 `2010416` 在 v006 上用该 bundle 恢复。它识别旧的未完成
`geometry_repair/iteration_000`，从 `iteration_001` 重做必要局部轮次，没有重跑已完成的正式
20 万步 LAMMPS precleanup。局部修复再次把键长 hard fail 从 157 降为 0，最大偏差为
`0.049480 Angstrom`，穿环为 0；随后成功越过上次的 checkpoint topology-closure 故障并进入
first-dry 11 ns GROMACS 分段。观测到前五段均 `advanced=True, returncode=0`，时间推进到
`2048.9/11000 ps`。这说明当前 bundle 的节点临时工作区、相对路径和完整 topology bundle
已经在真实移动工作目录中协同生效；仍需继续监控直至整个任务和退出回传完成。

`2010416` 随后完成 first-dry 11 ns 的全部 27 个 GROMACS 分段，每段均
`advanced=True, returncode=0`，终态精确达到 `11000.0 ps`。pre-crosslink 局部修复也将键长
hard fail 从 154 降为 0、穿环从 1 降为 0，最大键长偏差为 `0.056118 Angstrom`；selector
随后成功选择完整的 `80/80` 个交联对。这些结果均已由 wrapper 在失败退出时同步回持久目录，
因此后续续跑必须复用 first-dry 终态和已验证上游阶段。

本轮最终错误发生在 counterion 力场确认：portable `.cpgpkg` 内容按设计以 `0444` 解包，运行
副本中的 `ffnonbonded.itp`、`atomtypes.atp` 和 `ions.itp` 已完整包含预期 BOSS 5.1 Cl- 记录，
但 `ensure_boss51_chloride_forcefield()` 在确认现有 `ions.itp` 字节完全一致后仍无条件调用
`write_text()`，因此对只读文件触发 `PermissionError`。这不是 Slurm rsync 权限错误，也不应通过
递归 chmod 整个 package 解决；不可变输入和参数文件只读本来就是有效完整性边界。

修复把 counterion 安装器落实为真正幂等：`ions.itp` 缺失时才创建；已存在且字节一致时只读
复用、不改变权限、不更新时间或哈希；内容冲突仍硬失败。新增回归先生成完整 Cl- 力场，再把
三个参数文件设为 `0444`，确认第二次调用成功、`atomtype_added=false`、
`ions_itp_added=false` 且三个 SHA256 全部不变。counterion、portable package 和 first-dry
针对性测试为 `46 passed`，完整测试为 `589 passed, 8 skipped`；compileall 和
`git diff --check` 通过。

只读 counterion 力场复用修复提交为
`e956b5d64b95e05f3cf42cf6b515aa0bf9aac6de`（`Reuse immutable counterion force fields`）。
对应不可变 bundle 为 `dist/crosspargen-slurm-bundle-e956b5d.tar`，大小
`2,551,101,440` 字节，SHA256
`9f0465a3f5c47a1430cf9fdbf996a1dd93d3fe4a735c952264bf5712fac1b553`；八套 80/100
提交脚本均已切换到该 release。

system091/80 作业 `2010500` 使用该 bundle 在 v006 恢复，但在约一分钟内、进入任何新昂贵计算
前由 GROMACS wall contract 拦截。first-dry `topol.top` 的分子 `.itp` 与墙 overlay 均存在，
唯一缺失依赖是 `forcefield.itp`：pdb2gmx 在作业 `2010416` 中写入了带该次私有工作区前缀的
绝对 include：
`/scratch/terry/CrossParGen-2010416.../package/generated_forcefield/PYRIDINE_091_LIGPARGEN_FULL.ff/forcefield.itp`。
旧工作区按事务规则已在成功回传后删除，因此下一作业不能解析该路径。这与先前 JSON 中旧 PDB
绝对路径属于同一可移植性问题，但载体是 GROMACS topology 文本。

修复在统一 wall contract provision 前增加受管理 force-field include rebinding。只有拓扑中
恰好存在一个 `.ff/forcefield.itp` include、当前 package 恰好提供预期力场、且旧 include 已经
失效时，才将其改写为相对于当前 topology 的路径；如果旧 include 仍可解析且内容与包内力场
一致，则原样保留；现有内容冲突、未知力场目录名或 include 数量异常均硬失败。历史 `10Q5.ff`
只作为已知旧别名接受，不扩展成任意目录搜索。迁移审计记录旧路径是否存在、旧/新哈希、相对
路径和策略版本。该迁移发生在 completed first-dry 语义复用判定中，因此不会因临时目录变化
重跑已经完成的 11 ns。

用 `2010500` 回传的真实 topology 在 `/tmp` 做隔离验证后，旧绝对 include 被改写为
`../generated_forcefield/PYRIDINE_091_LIGPARGEN_FULL.ff/forcefield.itp`，其他 include 未改变。
墙合同、first-dry、topology bundle 和 resume 针对性测试为 `57 passed`，完整测试为
`591 passed, 8 skipped`；compileall 与 `git diff --check` 通过。

用户再次强调，当前阶段只处理 bundle 生产链，随后再系统审视 CrossParGen 是否存在过多状态、
兼容别名、重复 validator 或把内部部署差异暴露为用户选项的累赘。当前修复不增加任何服务器
架构选项；共享机械盘、节点 scratch 或全本地 SSD 仍由同一 Slurm wrapper 生命周期适配。

上述第一版 force-field include 修复提交为
`79bd59c3e6002f0eb237e108a1e1a6d8c0485563`（`Rebind stale GROMACS forcefield
includes`）。对应 clean bundle 为 `dist/crosspargen-slurm-bundle-79bd59c.tar`，大小
`2,551,111,680` 字节，SHA256
`7e610881a4f66eba84df2748c64b2b59b36560b857e47c7942a2a6f232f0259f`。

system091/80 验证作业 `2010509` 在 v006 上通过 bundle 安装、两套 doctor 和 portable package
验证后，于 74 秒内被 topology materializer 拦截，没有启动昂贵计算。第一版迁移已把失效绝对
路径改成 `../generated_forcefield/PYRIDINE_091_LIGPARGEN_FULL.ff/forcefield.itp`，wall contract
因此不再报告 missing include；但 cleanup bundle 以 topology 所在目录作为发布安全根，正确把
跨出该根的 `..` 标为 `unsafe_relative`。这说明“相对路径”还必须绑定明确的自包含发布边界，
不能仅以 `..` 代替绝对路径，更不能为了本例放宽路径穿越保护。

第二版修复改为在 wall/force-field 合同迁移时调用统一 `materialize_topology_bundle()`，将包内
受管理力场的完整 include closure 发布到 topology 同目录下的系统命名 `.ff` 目录，并把顶层
include 写成 `PYRIDINE_091_LIGPARGEN_FULL.ff/forcefield.itp`。目标均为普通文件，不依赖旧
Slurm 工作区、包外 sibling 或符号链接。已有本地且内容等价的力场闭包保持不变；外部但等价的
include 和失效旧 include 才迁移；内容冲突、未知目录名和多重 forcefield include 继续硬失败。

使用 `2010509` 回传的真实拓扑在隔离目录验证后，force-field closure 本地化成功；随后不提供
任何 resolver root 再次 materialize topology，结果 `accepted=true`、
`portable_without_resolver_roots=true`、`unsafe_include_paths=0`。相关针对性测试为 `67 passed`，
完整测试仍为 `591 passed, 8 skipped`；compileall 与 `git diff --check` 通过。

自包含 force-field 发布修复提交为
`216406b80cd449294cf037967dcfdfacf895d868`（`Materialize portable GROMACS
forcefields`）。对应 clean bundle 为 `dist/crosspargen-slurm-bundle-216406b.tar`，大小
`2,551,111,680` 字节，SHA256
`c2e709a427a6500b3a3dd1410b12d33777bd1d05fbad38b931a8dbcfed9623ae`。

system091/80 作业 `2010517` 使用该 bundle 后，于约一分钟内越过拓扑 include-closure 检查，
但在 `run_cleanup_profile()` 的输入存在性检查失败。原因是
`first_dry_relaxation_audit.json` 的 `relaxed_structure` 和 `relaxed_topology` 仍由 completed-stage
迁移代码写成上一次作业 `2010509` 私有工作区的绝对路径。first-dry 本地终态及其新自包含拓扑
实际已经随 wrapper 完整回传，只是执行层直接使用审计字符串，没有按当前 package 根解析。

修复将这两个 package-owned 字段与先前装箱 PDB 字段采用同一合同：新写入和 completed-stage
迁移都序列化为 `first_dry_relaxation/...` 相对路径；消费时绑定当前 `package_dir` 并拒绝路径
穿越。共享 first-dry candidate 不再手工复制顶层 topology 和 `*.itp`，而是调用统一 topology
materializer 复制完整 `.ff/.itp` 闭包，并同样写相对终态路径。旧审计中的绝对路径仍可在源文件
存在时读取；当旧一次性路径失效但标准本地终态通过语义验证时，completed-stage 迁移会将审计
规范化为当前相对路径，不重跑 11 ns。

first-dry、resume、cleanup、ordinary mode、wall 和 topology bundle 针对性测试为 `80 passed`；
完整测试为 `591 passed, 8 skipped`，compileall 与 `git diff --check` 通过。

用户进一步要求将工作边界收紧：当前先集中把 Slurm bundle 的真实生产链路跑通，不在同一轮中
顺手重构整个 CrossParGen。bundle 和主程序仍保持单一运行语义；是否把作业暂存到节点本地
`/scratch`、退出时如何回传及清理，全部由 Slurm wrapper 处理，不向 CrossParGen CLI 暴露
服务器架构模式。待 091/181/271/361 的 80/100 八套任务稳定后，再单独审查全仓库中重复状态、
兼容别名、重复 validator、重复恢复判定和不必要选项，先形成可验证的减负清单，再做有限修改。

使用 `f56ab18d167a144c359f386e17591881b0957078` bundle 的 system091/80 作业
`2010524` 在 v006 上完整成功，Slurm 状态为 `COMPLETED`、退出码 `0:0`、耗时 `03:47:54`。
它不仅越过此前所有 bundle 可移植性故障，还完成 first-dry、80 条交联、post-crosslink cleanup、
正式退火及自适应能量搜索。搜索在第 6 轮因连续两轮无显著改善而正常饱和，最佳结构来自第 4 轮，
最佳势能为 `-529223.88 kJ/mol`。`dry2d_completion_audit.json`、
`formal_annealing_audit.json`、能量搜索及其 post-QC、post-crosslink cleanup 和最终 QC 均为
`accepted=true`；最终 `Fmax=69.720764`，bond/angle/piercing fail count 均为 0。

wrapper 的 `slurm-workspace-2010524.txt` 证明 bundle、runtime 和 work directory 均位于节点本地
`/scratch/terry/CrossParGen-2010524...`，生命周期为
`transactional_private_workspace_v1`；退出时完整同步回 `/store`，随后节点临时目录已经删除。
因此 `f56ab18` bundle 已达到单套端到端生产验证门槛，可以开始提交其余七套 80/100 任务。

确认队列中没有同名残留任务后，其余七套均从 w000 提交：091/100=`2010691`、
181/80=`2010692`、181/100=`2010693`、271/80=`2010694`、271/100=`2010695`、
361/80=`2010696`、361/100=`2010697`。所有脚本都使用同一 `f56ab18` release、`gpu`
partition、8 个物理核心和 1 张 GPU，不指定具体节点。首批 091/100、181/80、181/100、271/80
分别在 w000、v005、v006、v007 启动，全部完成 10/10 链初始装箱且 stderr 为空；271 没有复现
旧包中 15.12 nm 历史盒长造成的装箱停滞。w000 的 Slurm 拓扑为 12 physical cores × 2
threads/core；该任务 `ReqTRES=cpu=8`、`CPUs/Task=8`，但 core 粒度分配显示
`AllocTRES=cpu=16`，这是 8 个物理核心对应的 16 个硬件线程，而不是申请了 16 个物理核心。

首批任务日志还显示局部几何 QC/repair 子命令仍收到历史默认值 `--jobs 32`。Slurm cgroup
会把这些 worker 限制在已经分配的 8 个物理核心内，因此没有越界占用节点资源，也不需要取消
当前任务；但 4 倍超额订阅会增加调度开销，属于 bundle 收尾时应消除的内部硬编码。修复不应
再增加一个让用户选择服务器架构或 worker 数的 CLI 选项，而应让 first-dry、pre-crosslink 和
post-crosslink cleanup 的几何 worker 数统一继承已经过 `runtime_resources` 验证的有效物理核心
宽度，并增加参数贯通测试。为保持本轮端到端验证的单变量性质，运行中的 `f56ab18` release
暂不替换；先继续观察是否存在更高优先级的真实生产错误，再一次性完成 bundle 收尾修复。

system091/100 作业 `2010691` 使用 `f56ab18` bundle，于完成 first-dry、pre-crosslink cleanup
和 100 对正式 selector 后，在全原子交联结构生成阶段退出；未启动 post-crosslink topology、
counterion、LAMMPS 或 GROMACS。根因不是 selector 约束、墙 cutoff 或通信距离，而是 link 12
的 XLK 完整原子包络：旧实现先按两个连接端点的墙距和支化位点 clearance 选定唯一目标方向，
随后只允许完整 XLK 绕端点连线旋转。对该已选方向做 `0.01 degree` 全周扫描后，最佳最小墙距
仍只有约 `1.45465 A`，低于既定 `1.5 A` 原始放置硬门槛；因此单纯加密轴向旋转不足以解决，
也不能通过降低门槛掩盖。

修复保持 selector 的 100 对交联边和所有硬约束不变，并保持 `1.5 A` 墙距不变。构建器先尝试
原有首选端点目标方向；只有完整 XLK 经固定端点 UFF 拟合和轴向旋转后仍无法满足墙距时，才按
既有、确定排序尝试其他端点目标方向。每个候选仍执行完整包络、严重重叠和墙距评价；首选可行
时仍只拟合一次。审计新增 fallback policy、候选总数、实际尝试数、选择 rank/order 和逐次结果。
若所有候选仍不可行，原有硬失败保持不变，不会接受危险结构。

在生产 package 的只读精简副本上复用原 100 对 selector plan 做真实 raw-build 回归，100 个
XLK 全部生成且 `crosslinker_z_bounds_failure_count=0`。原失败 link 12 在第二个排序候选
（原始生成顺序 55）即满足完整包络墙距，其他 99 个 link 保持首选路径。针对性测试为
`49 passed`，完整测试为 `593 passed, 8 skipped`；compileall 和 `git diff --check` 通过。

用户再次要求审视 CrossParGen 是否因持续兼容修复积累了过多状态、选项和重复判断。该审查是
必要的，但当前仍先集中完成不可变 Slurm bundle 与八套生产任务；不会在这个故障修复中混入
全仓状态机重构。生产验证完成后将单独盘点 planner/executor 重复状态、兼容迁移、审计层级、
路径别名和可合并参数，并以删除冗余而不是新增用户选项为原则处理。

XLK 方向回退修复提交为
`ad4c8b6eac46f74df8292390b6d1d2c433e7b40d`（`Retry wall-safe crosslinker target
directions`）。对应不可变 bundle 为 `dist/crosspargen-slurm-bundle-ad4c8b6.tar`，大小
`2,551,121,920` 字节，SHA256
`bf715ee15b085dc51eb8c67661bffac844bb5af88e8159391412d67f57a82b9d`。解包后的三套环境
归档均通过 SHA256 校验；manifest 记录同一完整 commit、`tracked_worktree_dirty=false`，应用
源码包含 `crosslinker_full_envelope_target_fallback_v1`。八套提交脚本均已指向该 release；
system091/100 使用原 run-dir 的恢复任务为 `2010770`，提交时因四个计算节点均被现有生产任务
占用而排队，不影响已运行任务的私有 bundle 副本。

等待生产 slot 期间，针对日志中的 `--jobs 32` 做了最小资源收口。cleanup worker 数不新增 CLI，
而由唯一的 `validate_build_resources()` 根据已验证的 GROMACS ntomp、LAMMPS CPU ranks、GPU
ranks/Kokkos threads 计算，并受当前可用物理核心数上限约束；dry2d、bulk3d、ordinary mode 的
first-dry、pre-crosslink 和 post-crosslink cleanup 只消费该审计结果。因而 8-core Slurm 作业
自动得到 `--jobs 8`，12-core 作业得到 12；即使 cpuset CPU 编号不连续也不作连续编号假设，
有额外空闲核心时也不会超过用户已请求的计算宽度。针对性测试为 `45 passed, 1 skipped`，完整
测试为 `594 passed, 8 skipped`，compileall 与 `git diff --check` 通过。

资源收口提交为 `8e7663e593f74df1f54aaec9c6d2a40883b9cc37`（`Derive cleanup workers
from validated resources`）。包含 XLK fallback 和 8-core cleanup worker 修复的最终不可变 bundle
为 `dist/crosspargen-slurm-bundle-8e7663e.tar`，大小 `2,551,121,920` 字节，SHA256
`f44333cde0ac7955bfefd3d4851d76d4be768d1fa19c58b3cfc4641ae1e8426b`。三套环境校验通过，
manifest 记录完整 commit 且 tracked worktree clean；八套提交脚本通过 `bash -n` 并统一指向
`server-releases/8e7663e`。

当最终 bundle 发布时，system091/100 恢复任务 `2010770` 及 system361/80、361/100 的旧提交
`2010696`、`2010697` 尚未获得节点、运行时间均为 0。为避免它们启动后继续使用旧 worker 资源
行为，在确认三者状态均为 PENDING 后取消并用最终 bundle 原目录重提：system091/100=`2010777`、
system361/80=`2010778`、system361/100=`2010779`。这没有丢弃任何计算结果；其余四个正在运行的
任务继续使用各自提交时复制到私有工作区的 `f56ab18` bundle，不受 release 指针更新影响。

system181/100 作业 `2010693` 随后完成端到端生产流程，Slurm 状态为 `COMPLETED 0:0`，总耗时
`04:39:37`。共享目录中的 `dry2d_completion_audit.json`、`formal_annealing_audit.json`、
`post_annealing_dry_qc.json`、能量饱和审计及其 post-QC 和 `final_qc.json` 均为
`accepted=true`；自适应搜索在 cycle 5 达到 patience 条件，最佳结果来自 cycle 3，势能为
`-532902.56 kJ/mol`。最终 `Fmax=89.623352`，bond/angle/piercing fail count 均为 0。wrapper
完成向 `/store` 的同步后删除了私有 `/scratch/terry/CrossParGen-2010693...` 工作区。释放的 v006
节点随即启动最终 `8e7663e` bundle 的 system091/100 恢复作业 `2010777`；日志确认 bundle、
runtime 和工作数据均先进入该作业独有的 `/scratch/terry/CrossParGen-2010777...`，stderr 为空。

同一时段 system271/100 的生产路径验证了交联后几何闭环：正式 8-rank LAMMPS 完成 200000 步，
无 Lost atoms、NaN 或 dangerous neighbor build；初始键长和角度 QC 均为 0 failure，但检测到 45
个环穿越。ring push 将穿环降到 0，局部 bonded repair 和短 soft-LAMMPS 再将其引入的键长失败
降到 0。后续 L-BFGS 会把同一 XLK 键重新拉过同一芳环，因此进入已有的有限 EM retry 状态机；
该状态机最多尝试 5 次，最后切换到移动穿越键片段的 residual fallback，且最终仍要求 0 bond、
0 angle、0 piercing 和合格 Fmax。先让现有不同策略的最终 fallback 接受真实生产验证；是否根据
重复缺陷指纹提前切换，留待八套任务完成后的状态/冗余专项审查，不在当前 bundle 中增加选项。

system271/100 作业 `2010695` 最终以 `FAILED 2:0` 退出，证明已有 residual fallback 还存在一个
独立的执行缺口。5 次 GROMACS L-BFGS 都满足 Fmax，但同一 XLK 键及同一 B07 芳环反复形成
`bond_fail_count=7`、`piercing_count=1`。最终强 fallback 已成功移动穿越键片段，随后 soft-LAMMPS
输出达到 `bond_fail_count=0`、`piercing_count=0`、`max_abs_delta_A=0.030679`；程序却没有运行
预定的最终 steep EM。精确根因是 `_repair_to_pre_em_clean()` 返回的 reference helper QC 只有
bond/detect，没有 angle；force/residual fallback 随即用要求 angle 的完整硬门槛检查这份精简
QC，把“字段未提供”误判为“几何不合格”，提前返回 `accepted=false`。

修复不改变任何物理阈值，也不新增运行模式：两个 fallback 都在 soft repair 后调用统一 `_qc()`
重新计算完整 bond/angle/piercing/planarity 指标；精简 helper 结果保留为 `reference_qc`，正式判定
只消费完整 `qc`。仅当完整 QC 通过时才进入最终 steep，最终结果仍必须再次通过 Fmax 和全部几何
硬门槛。新增两个隔离回归分别覆盖 force fallback 与 residual fallback，并模拟本次“reference
QC 缺 angle、full QC 合格”的生产状态；针对性测试 `19 passed`，compileall 和
`git diff --check` 通过。

上述修复以提交 `45676869aebfb3c05df01158973e025cac7fda53`（`4567686`，
`Validate complete QC after cleanup fallbacks`）推送到 GitHub。随后使用既有、已验证的
`xpoly-gpu`、`xpoly-qm` 和 `xpoly-lammps` 环境生成不可变
`crosspargen-slurm-bundle-4567686.tar`；外层大小为 `2551121920` 字节，SHA256 为
`bd17296b6ff5d383af1e048b4324da47462b7f355cdc92b4463acdd5c716c471`。解包后的三个环境归档
均通过 `checksums.sha256`，manifest 记录完整 commit、`tracked_worktree_dirty=false`，运行模块中
存在本次完整 QC 修复。发布目录为 `dist/server-releases/4567686/crosspargen-slurm-bundle`；旧 release
未覆盖。八套提交脚本的未来提交指针统一切换到该 release，shell 语法检查全部通过。

system271/80 作业 `2010694` 完成端到端生产流程，Slurm 状态为 `COMPLETED 0:0`，总耗时
`05:02:04`。共享目录中的 completion、formal annealing、post-annealing dry QC、adaptive energy
saturation 和 final QC 审计全部 `accepted=true`；最终 `Fmax=82.196671`，bond、angle、piercing
fail count 均为 0。失败的 system271/100 保留原 run-dir 和既有检查点，使用 `4567686` 重提为
作业 `2010944`；预期由自动恢复机制复用 first-dry、正式 200000 步 LAMMPS 和已有几何中间产物，
只从最后一个必要的 fallback/完整 QC 边界继续。

system181/80 作业 `2010692` 随后也完成端到端流程，Slurm 状态为 `COMPLETED 0:0`，总耗时
`05:14:56`。completion、formal annealing、post-annealing dry QC、adaptive energy saturation 和
final QC 审计全部 `accepted=true`；自适应搜索在 cycle 6 达到两轮无显著改善的 patience 条件，
最终 `Fmax=71.08474`，bond、angle、piercing fail count 均为 0。此时 `2010944` 仍仅因 Slurm
`Resources` 排队，尚未创建运行工作区或改写 system271/100 的既有结果。

网络中断后继续检查发现，system271/100 的 `4567686` 恢复作业 `2010944` 已在 v005 运行
`00:11:40` 后以退出码 1 结束。它没有重跑 first-dry 11 ns 或 post-crosslink 200000 步正式
LAMMPS，而是从 `pre_crosslink_source` 的几何候选继续；短 soft-LAMMPS 后 bond、angle、piercing
和 wall QC 均通过，最终却报告 counterion `expected_count=200`、GRO/TOP 实际均为 0。根因是
cleanup helper 从 run package 全局查找后生成的 post-crosslink counterion audit，并把它无条件
应用于所有 cleanup profile，导致后期 provenance 反向污染未交联 pre-crosslink 阶段。

修复将 counterion contract 绑定到 cleanup profile：仅 `post_crosslink_product` 读取并严格验证
全局 Cl- 插入审计；`initial_packed_source`、`pre_crosslink_source` 和 `non_crosslinked_final`
明确要求 0 个 Cl-，checkpoint context 也记录 0，并将 counterion provenance 标记为该阶段不适用。
post-crosslink 对数量、坐标和 provenance 的硬门槛保持不变。新增回归在 run package 已存在
200 个 Cl- 审计时分别验证：pre-crosslink 的 0/0 坐标与拓扑必须通过，post-crosslink 的 0/0
必须失败；另验证 pre-crosslink checkpoint 不得携带后期 counterion provenance。

该修复提交为 `cc5c4a088551f38ef0a55e55e19a1348851110cd`（`cc5c4a0`，
`Isolate counterion state by cleanup profile`）。针对性测试 `37 passed`，全量测试
`598 passed, 8 skipped`，compileall 与 `git diff --check` 均通过。不可变
`crosspargen-slurm-bundle-cc5c4a0.tar` 大小为 `2551121920` 字节，SHA256 为
`248fe0a0f0714e92b2010314f5d04db6942278bbf530bdeebed04ce24818fccb`；三个环境归档哈希、
manifest commit、clean tracked worktree 和包内修复均已验证。八份未来提交脚本统一切换到
`dist/server-releases/cc5c4a0/crosspargen-slurm-bundle`，system271/100 从原 run-dir 再次提交为
作业 `2011207`。

继续监控确认 system091/100 作业 `2010777` 已完成端到端生产流程，Slurm 状态为
`COMPLETED 0:0`，总耗时 `03:08:52`。`dry2d_completion_audit.json`、正式退火、退火后
dry QC、自适应能量搜索和最终 QC 均为 `accepted=true`；自适应搜索在 cycle 5 达到 patience
条件，最终 `Fmax=87.33532`，bond、angle、piercing fail count 均为 0。该结果由作业提交时的
不可变 `8e7663e` bundle 产生，并在退出前完成了从私有 scratch 工作区到共享 run-dir 的事务同步。

system361/100 作业 `2010779` 使用同一旧 bundle 在 `02:49:20` 后以 `FAILED 2:0` 退出。五次
GROMACS L-BFGS 均达到 Fmax 目标，但会重复形成同一局部缺陷，最终审计仍为
`bond_fail_count=7`、`piercing_count=1`。residual fallback 的强 push 加短 soft-LAMMPS 已把
候选结构恢复到 `bond_fail_count=0`、`piercing_count=0`、`max_abs_delta_A=0.042146`，但旧
bundle 正好缺少提交 `4567686` 已加入的 soft 后完整 angle/planarity QC，因此把精简 helper QC
中的缺字段当作失败，没有进入最终 steep。这个真实结果再次验证 `4567686` 修复对应的就是当前
失败边界，而不是新的化学、墙或 MPI 问题。

在上述两个旧作业退出后，原先为避免影响运行中私有副本而保留旧 release 的
`091/100`、`361/100` 提交脚本均切换到 `cc5c4a0`，八份 future submission 脚本至此实际统一，
且均保持 `--cpus-per-task=8`。system361/100 保留原 run-dir 和全部昂贵中间产物，以最新 bundle
重提为作业 `2011250`；自动恢复应复用 first-dry、selector、正式 200000 步 LAMMPS 等已验证
阶段，从 residual/full-QC 边界继续。

system361/100 的最新 bundle 恢复作业 `2011250` 在 `00:37:53` 后以退出码 1 停止，严格完整 QC
正确阻止了不合格结构进入 GROMACS。同步回来的 `pre_em_geometry_repair_audit.json` 证明 wall、
counterion、connectivity、固定盒高和 bond/piercing 均通过，其中 bond fail 已为 0、piercing 为 0；
唯一硬失败是集中在局部聚合物残基 1100--1103 的 `angle_fail_count=7`，最大角度偏差约
`73.16 deg`。直接根因是 legacy `cleanup_to_soft_clean()` 的循环停止条件只检查 bond 和 piercing；
外层直到循环结束后才运行完整 angle QC，因此无法把角度失败反馈给几何修复循环。

修复保持单一 cleanup 流程和现有硬门槛：共享 `_repair_to_pre_em_clean()` 在每次 legacy soft
cleanup 后统一运行 CrossParGen 完整 bond/angle/piercing/planarity QC；当 bond、piercing 和参数
完整性均通过、仅仍有角度硬失败时，调用仓库内已有的保守 angle-relief（25 度触发、8 度目标、
每步最大 0.025 A），再运行完整 QC。若 angle-relief 暂时引入 bond 偏差，输出自动重新进入同一个
soft cleanup；该闭环最多进行 3 轮，不增加 CLI/服务器模式，不放宽 missing parameter、wall、
counterion、connectivity 或几何阈值。

新增两项隔离回归，分别验证 soft 后 angle-only failure 会触发 relief，以及 relief 引入 bond failure
后必须重新进入 soft cleanup。cleanup 针对性测试 `58 passed, 4 skipped`，全量测试
`600 passed, 8 skipped`，compileall 与 `git diff --check` 通过。另将本次 system361/100 失败候选
只读复制到 `/tmp` 做真实 37120 原子验证：angle-relief 将 angle fail 从 7 降为 0，随后短
soft-LAMMPS 将临时产生的 18 条 bond failure 清为 0；最终完整 QC 为 bond=0、angle=0、
piercing=0。验证未修改生产 run-dir，也未启动正式制膜或长时间退火。

该闭环修复已提交并推送为 `8b3ff2c4b27347b66ffe85a4a20f1ec47f780c61`（`8b3ff2c`，
`Close pre-EM angle repair loop`）。网络中断后继续执行既定生产目标时，仓库仍处于该 clean
commit；system361/80 作业 `2010778` 正常运行并已完成正式 11 ns，进入自适应能量搜索第 3 轮；
system271/100 作业 `2011207` 正常运行，正式退火已推进至约 2.93 ns，所有已完成分段均为
`returncode=0`。两项运行作业保持其提交时的私有 bundle，不因未来发布指针变化而受到影响。

随后使用既有、已验证的 `xpoly-gpu`、`xpoly-qm` 和 `xpoly-lammps` 环境生成不可变
`dist/crosspargen-slurm-bundle-8b3ff2c.tar`。归档大小为 `2551121920` 字节，SHA256 为
`f0613ad2fa4d7fd62aaaebb71c14455e3230fb8326e9b222b0bb336201079deb`；三个环境归档均通过
`checksums.sha256`，manifest 精确记录完整 commit 且 `tracked_worktree_dirty=false`，发布副本
源码也检出新的 angle-relief 闭环。独立发布目录为
`dist/server-releases/8b3ff2c/crosspargen-slurm-bundle`，没有覆盖任何旧 release。八份 80/100
未来提交脚本统一切换到该目录并全部通过 `bash -n`；服务器架构选择、scratch staging、退出同步
仍完全由同一 Slurm wrapper 生命周期处理，没有增加 CrossParGen CLI 模式或用户选项。

system361/100 使用该 bundle 恢复为作业 `2011329` 后，日志在 package validate 之后长时间没有新
输出。只读重算 resume planner 发现它错误选择了 `all_atom_crosslinked_build`：旧
`full_raw_build_audit.json`、`copolymer_topology_audit.json` 和 counterion audit 保存的是前一作业
私有 `/scratch/terry/CrossParGen-<job>/work/run/package/...` 绝对路径；结果同步回共享目录并清理
私有 scratch 后，这些路径必然失效。作业因而重建交联结构和 topology，并会使此前完成的 LAMMPS
及几何修复检查点失配。确认作业仍处于可安全事务同步的阶段后取消 `2011329`；Slurm 最终为
`CANCELLED 0:0`，wrapper 已把工作目录同步回共享 run-dir 并清理私有 scratch，没有遗留进程。

本次讨论进一步明确了设计边界：CrossParGen 不应增加“共享盘服务器/本地 SSD 服务器”模式或让
用户选择 staging 策略。CrossParGen 只维护一套相对于 `run/package` 的工作流；是否复制到节点
scratch、退出时 rsync 以及临时目录生命周期均由 Slurm wrapper 负责。这样同一程序也可在全 SSD
服务器直接运行。审计文件以后将 package 内产物写为相对路径；旧绝对路径只允许按精确
`<run-dir>/package` 后缀重定位到当前 package，拒绝目录遍历、任意 basename 搜索和无来源文件。
topology include 采用同一受控重定位规则，并在重新发布时改写为可移植相对 include。

检查还发现，旧作业其实已留下六轮完整事务检查点
`geometry_repair/iteration_000..005/completed_audit.json`。每轮都自带输入/输出 GRO、完整 topology
include closure、文件哈希、LAMMPS 语义哈希、bond graph、边界条件和 counterion 数量。因此，后来
无意重建的上游 raw topology 不应反向否定这个更靠后的、自包含的物理状态。恢复规则改为先验证
检查点内部哈希与 include closure，再验证 PBC、盒高、墙模型、Cl- 数量、GRO/topology 原子映射及
bond graph 绑定；全部通过后，成对恢复该检查点的 GRO 与 topology，运行当前版本 fresh full QC。
它不会直接被标成 accepted；QC 合格才进入 GROMACS，不合格则从该轮之后继续局部修复，绝不重跑
最初 20 万步 LAMMPS。任何 counterion 数、边界、原子映射或 topology 图变化仍会硬拒绝复用。

针对 system361/100 共享目录的只读 planner 验证显示：all-atom build、pdb2gmx topology 和
counterion insertion 均为 `valid/reuse`；post-crosslink LAMMPS 为
`superseded_pending_validation/validate_downstream_checkpoint`；pre-EM 为
`resumable/resume_next_iteration`，选择 `iteration_005`，恢复边界为
`pre_em_geometry_repair`。验证过程中禁止 planner 写生产目录，没有启动 LAMMPS、GROMACS 或正式
制膜。新增回归覆盖受控旧路径重定位、路径穿越拒绝、检查点目标不变量、planner/executor 一致性，
并用“调用即报错”的 fake precleanup 证明恢复会成对物化 checkpoint GRO/topology 而不会重跑
LAMMPS。相关测试 `83 passed`，全量测试 `604 passed, 8 skipped`，compileall 与
`git diff --check` 均通过。

上述可移植续跑修复已提交并推送为
`6b7e51384b140cc8613cfca191e10896de50b710`（`6b7e513`，
`Make dry2d resume paths portable`）。随后用既有 `xpoly-gpu`、`xpoly-qm`、`xpoly-lammps`
环境构建不可变 `dist/crosspargen-slurm-bundle-6b7e513.tar`；归档大小为 `2551142400` 字节，
SHA256 为 `14c55ed78bcfcc3b8ead66e3fc1c6298bdf4fd25b025c38ee9b9d4d2ec3f060f`。
三个内嵌环境均通过 `checksums.sha256`，manifest 精确记录该完整 commit 且
`tracked_worktree_dirty=false`，发布副本源码中也验证了受控路径重定位和 checkpoint
topology/GRO 成对恢复实现。独立发布目录为
`dist/server-releases/6b7e513/crosspargen-slurm-bundle`；旧 release 没有覆盖。八份 80/100
未来提交脚本仅机械更新该不可变 release 指针并全部通过 `bash -n`，其余 Slurm 参数保持不变。

system361/100 随后以该 release 提交为作业 `2011456`。bundle 安装、三个内嵌环境校验和、auto-dry2d
与 gromacs-gpu-dry2d doctor、化学包验证均通过，但在任何重建或模拟启动前，流程先检查
`pre_crosslink_source` 的历史几何检查点时触发 `TypeError: int(None)`。该阶段尚未插入 Cl-，旧
checkpoint context 合法地记录 `counterion_count=null`；新 target assessment 把字段直接传给
`int()`，未将旧字段缺失视为普通不兼容。修复让 `null`/缺失计数产生
`counterion_context=false` 并拒绝该 checkpoint，而不是异常退出；post-crosslink 仍必须精确匹配
200 个 Cl- 的 context、GRO 和 topology 数量。新增 null-count 回归后，针对性测试 `30 passed`，
全量测试仍为 `604 passed, 8 skipped`，compileall 和 `git diff --check` 通过。作业 `2011456`
退出时由 wrapper 正常同步，未启动 all-atom rebuild、LAMMPS 或 GROMACS，也未丢失旧检查点。

该边界修复提交并推送为 `5990e507eb541e5b8d277a296b93f91312970c12`（`5990e50`，
`Handle legacy null checkpoint context`）。不可变
`dist/crosspargen-slurm-bundle-5990e50.tar` 大小为 `2551142400` 字节，SHA256 为
`d9206131665db39f28baa8d6386d6fc0b3427b49ffed8be05f3da44d179eb2d8`；三个环境校验和、clean
manifest commit 及包内 null-safe 代码均已验证。发布目录为
`dist/server-releases/5990e50/crosspargen-slurm-bundle`，八份 future submission 脚本统一切换并
通过 `bash -n`，旧 release 继续保留且未被覆盖。

system361/100 使用 `5990e50` 恢复为作业 `2011513` 后越过了 legacy null checkpoint 边界，但在
约 5 分 44 秒后退出。现场日志证明 selector 被再次执行并重新选择了 100 对位点，随后执行器报
`accepted_resume_plan_runtime_mismatch`：规划器把 counterion insertion 判为 reuse，而运行时已
找不到完整的旧 counterion population。同步回来的目录进一步显示，raw GRO/topology 已被上游
重建为不含 Cl- 的状态，而 `geometry_repair/iteration_005` 仍保存自包含的、含 200 个 Cl- 的
GRO/topology 原子化检查点。这不是 100 条交联剂的容量问题；091/100 和 181/100 已完成，271/100
仍正常运行。真正触发条件是 system361/100 独有的多版本旧 run-dir 状态。

根因分为三项。第一，selector provenance 仍按已删除的 Slurm scratch 绝对路径做字符串相等比较，
虽然源 GRO 哈希和 package 内相对位置均未改变，仍会重复 selector。第二，planner 能验证下游
原子化检查点，但 executor 仍把已缺失的 counterion 中间审计作为进入 cleanup 的前置条件。第三，
pre-crosslink cleanup 虽已由 planner 判为 reuse，执行器仍无条件调用 cleanup wrapper，且 wrapper
不能重定位旧 scratch 中记录的 final GRO/topology，因而可能无谓重跑 GROMACS EM。

修复保持单一工作流且不增加 CLI/服务器模式：selector source 改存 package 相对路径，旧
`.../run/package/...` 路径只按受控锚点迁移；迁移时保留旧 selector fingerprint，使已有 all-atom
raw build 可由精确输出哈希和 selector provenance 安全迁移。cleanup executor 现在消费 planner
的 reuse 动作；可验证时重定位并复用 accepted terminal，无法验证则在昂贵计算前 fail closed，
不允许静默重跑。若自包含几何检查点通过 PBC、盒高、墙模型、目标 Cl- 数、GRO/topology 原子数、
bond graph、LAMMPS topology 语义及文件哈希全部检查，planner 会把缺失/陈旧 counterion 中间阶段
标记为 `superseded_pending_validation`。executor 随后跳过重新插 Cl- 和最初 20 万步 LAMMPS，
成对恢复检查点 GRO/topology，并以 target contract 显式传入 200 个 counterion 做当前版本 fresh
full QC；只有 QC 通过才继续 GROMACS。检查点不匹配时仍硬拒绝复用。

本轮同时讨论了将 formal soft-NPT 从 200000 步减为 100000 步。技术上可行，但 `run_steps` 是现有
检查点的物理有效性参数；在八套生产任务完成前修改会使缓存合理失效并破坏同一协议比较。因此先
保持 200000 步，待当前任务全部完成后再以异常键、角度、穿环、墙距、L-BFGS 初始 Fmax 和最终
接受率做 10 万/20 万步独立对照，不在本轮续跑修复中混入该变化。

提交前对共享盘 system361/100 做了禁止写审计的真实目录演算。新 planner 为
`accepted=True`，恢复边界仍为 `pre_em_geometry_repair`；pre-crosslink cleanup、all-atom raw build
和 topology gate 均为 `valid/reuse`，counterion insertion 与 post-crosslink LAMMPS 均为
`superseded_pending_validation/validate_downstream_checkpoint`，pre-EM 为
`resumable/resume_next_iteration`。进一步发现 first-dry audit 的 `selection_structure` 也是旧 scratch
绝对路径，统一接入 package 路径解析后，真实 selector provenance 验证变为 `accepted=True`、无失败
项并明确要求相对路径迁移。针对性测试最终为 `39 passed`，全量测试为
`606 passed, 8 skipped`；compileall 和 `git diff --check` 通过。

使用该实现和不可变 `a44e6f2` bundle 提交的 system361/100 作业 `2011607` 证明，规划器与执行器
已经在昂贵阶段上对齐：任务没有重跑 selector、Cl- 插入或最初 20 万步 LAMMPS，而是成对恢复
检查点并从 `geometry_repair/iteration_006` 继续。该轮短 soft-LAMMPS 后 bond fail=0、angle
fail=0、piercing=0；独立 `pre_em_geometry_repair_audit.json`、cleanup L-BFGS 和 cleanup final QC
均 accepted，L-BFGS Fmax 为 `89.242188`。任务最终仍退出的原因不是结构失败，而是最终中和验收
重新读取了 `crosslinked_full_2d_raw/topol.top`。这个上游 raw topology 来自 counterion 中间阶段
被下游检查点取代之前，`[ molecules ]` 中没有 `CL`；与此同时真正完成 cleanup 的
`cleanup_profiles/post_crosslink_product/workdir/topol.top` 明确含有 `CL 200`，配对终态 GRO 也
含有 200 个 Cl-。旧验收于是错误报告 topology_counterion_count=0、gro_counterion_count=200。

修复让最终中和验收显式消费 cleanup profile 返回的成对终态
`final_structure + final_topology`，要求二者位于同一个 staged workspace，任一缺失或只提供一项
都会 fail closed。第二次中和 L-BFGS、counterion 数量/电荷、网络连通性和全部几何硬门槛仍照常
执行；没有复制或猜测旧 raw topology，也没有降低门槛。审计新增
`validation_input_source`、`validation_input_structure` 和 `validation_input_topology`，可直接证明最终
消费者使用的是哪一对终态。回归测试专门构造“raw topology 无 CL、可信 cleanup topology 有
CL 2”的恢复场景，确认只接受 cleanup 配对拓扑并完成最终验收。针对性测试为 `39 passed`，全量
测试为 `607 passed, 8 skipped`，compileall 和 `git diff --check` 均通过。

首次使用该修复的 system361/100 作业 `2011662` 在约 1 分 42 秒内 fail closed，尚未启动任何
LAMMPS 或 GROMACS。cleanup wrapper 已经成功验证旧 accepted terminal 并决定复用，但返回的
dictionary 仍原样保留 `2011607` 私有 scratch 中的 `final_structure`/`final_topology` 字符串；新
最终验收按这两个显式字段读取时因此得到 `FileNotFoundError`。修复将 cleanup 复用判定中已经通过
受控 package 锚点解析并实际存在的两个路径写回返回值和审计，同时记录
`resume_path_migration.final_structure_rebased` 与 `final_topology_rebased`。下游不再重复猜测路径；
无法通过既有解析、哈希、语义、边界和 connectivity 检查的终态仍不能复用。回归测试把 accepted
cleanup audit 的两个路径改成已删除 Slurm scratch 形式，确认复用结果返回当前 package 中真实文件
且不会再次调用 cleanup。针对性测试为 `39 passed`，全量测试为 `607 passed, 8 skipped`，
compileall 和 `git diff --check` 通过。

用户准备把已经完成的四套 80-crosslink 干膜转移到另一台服务器做溶胀模拟。核查确认正式交付物不是
中间 `formal_annealing/` 或某个 adaptive cycle，而是每个 run-dir 下通过最终候选选择后发布的
`run/package/make_membrane_crosslinked/` 自包含目录。该目录包含
`selected_dry_crosslinked_membrane.gro`、`topol.top`、体系命名的
`PYRIDINE_*_LIGPARGEN_FULL.ff/`、`posre.itp`、`crosspargen_wall_atomtypes.itp`、候选评分以及
`dry_stage_complete.json`/topology bundle 审计。相对 include closure 已完整发布，四套目录约
13--17 MB；跨服务器传输应整体复制该目录，避免只复制 GRO/TOP 而遗漏力场或辅助 ITP。
四个正式 GRO 的盒高均核验为 `10.00000 nm`；完整盒子分别为 091/80
`5.69180 x 5.69180 x 10.00000 nm`、181/80 `6.05704 x 6.05704 x 10.00000 nm`、271/80
`6.31266 x 6.31266 x 10.00000 nm`、361/80 `6.53081 x 6.53081 x 10.00000 nm`。

终态拓扑 lineage 修复提交为 `0cf4c2a4bc9872797e4fca6437aa14dbaa46ca97`，随后真实作业
`2011662` 又在任何模拟启动前暴露 cleanup reuse 返回值仍保留旧 scratch 字符串的问题；路径返回
修复提交为 `f70a42808e4a54d213eb3bee8686a591f61db443`。对应不可变 bundle
`crosspargen-slurm-bundle-f70a428.tar` 大小为 `2551152640` 字节，SHA256 为
`67db56a60112a94380bc91a407d04b30e8c71b0043c173d43692a342b56508b3`；三个环境校验、clean
manifest commit 和包内修复均已验证，八份提交脚本切换后全部通过 `bash -n`。

system361/100 随后提交为作业 `2011680`。真实运行没有再次执行 selector、counterion insertion、
初始 20 万步 LAMMPS 或局部几何修复；cleanup terminal 两个旧路径均被重定位到当前私有 workspace。
`neutral_final_validation_audit.json` 显示 `validation_input_source=cleanup_profile_terminal`，GRO 和
topology 中均为 200 个 Cl-，有效总电荷为 0，最终中和与 final QC 均 accepted，随后正常进入正式
11 ns GROMACS 退火。记录本段时已推进至 6.208 ns，所有分段 returncode=0。system271/100 已完成
正式 11 ns 并在 adaptive cycle 3 未满足能量收敛后按设计进入 cycle 4；这不是失败。两项仍在 Slurm
中运行，目标保持活动，最终完成状态需在作业退出后结合 sacct 和 completion audit 再确认。

后续核验确认 system361/100 作业 `2011680` 已以 `COMPLETED 0:0` 结束，
`dry2d_completion_audit.json`、formal annealing、post-EM、adaptive integration/post-QC 和最终
`make_membrane_crosslinked/dry_stage_complete.json` 均 accepted。当前八项生产任务只剩
system271/100 作业 `2011207`；其 adaptive cycle 5 能量为 `-519382.59 kJ/mol`，未优于当时最佳
`-523904.81 kJ/mol`，无改善计数为 `1/2`，因而按协议进入 cycle 6，并非失败。

用户要求报告四套 80-crosslink 干膜的拓扑和空间均匀性。直接读取最终 run-dir 审计确认：四套均为
80 个 XLK、160 个互不重复的反应端点，每条链严格 16 个端点，chain endpoint CV=0；无链内交联，
最小序列间隔为 3，最大未交联连续区段为 12（等于硬上限）。091/181/271/361 分别覆盖 40/41/40/42
个不同链对（总共 45 个可能链对），任一链对最多 4/4/4/5 条交联，每条链至少连接 7 个不同伙伴；
branch-index 精确配额均通过，selector refinement accepted 且 spatial guard violation=0。最终 topology
均通过 pdb2gmx/grompp，missing parameters=0；体系带 `160 Cl-` 后中性。最终几何 QC 的 bond、angle、
piercing、planarity、非周期 z crossing 均为 0，10 条高分子链形成单一连通网络
(`network_component_count=1`)。

最终发布结构均来自 adaptive search 的 best-observed-energy minimum。091/181/271/361 的膜面
`inplane_ratio` 分别为 1.0062/1.0141/1.0334/1.0058，厚度 CV 为
0.02523/0.02269/0.02911/0.02507，聚合物 XY 5x5 网格 CV 为
0.03018/0.02924/0.03114/0.03030，上下半膜不平衡度为
0.00859/0.00206/0.00352/0.00430，说明整体膜面、厚度和聚合物密度分布都很均匀。交联剂自身的
XY 5x5 CV 为 0.4927/0.4208/0.4023/0.4122，均略高于参考阈值 0.4；z 向 10-bin CV 为
0.3446/0.4330/0.2622/0.3666，其中 181 高于参考阈值 0.4。此次生产明确使用
`--uniformity-report-only`，故这些是比较用软指标，不推翻精确交联数、连通性和 post-QC 硬门槛；
四套最终 uniformity QC 本身均成功执行、数值有限且 accepted。

用户随后要求归纳 Slurm bundle 的修改。bundle 层的最终设计不是新增“服务器架构模式”选项，而是
固定采用同一个事务式生命周期，把服务器差异留给 Slurm wrapper 的 workspace 选择。bundle 现在
封装并校验 main/GROMACS、QM sidecar 和 LAMMPS/OpenMPI 三套环境，同时携带当前 CrossParGen
源码、`pe_cc_smoke` cleanup runtime、配置和脚本；manifest 记录完整 Git commit、dirty 状态、环境
来源和 SHA256，安装端无需 Conda 或网络，并由 `conda-unpack` 重定位前缀。BOSS、ORCA、用户
run-dir 和化学输入仍因许可/职责边界不进入通用 runtime bundle。

每个 batch job 固定创建唯一私有 workspace，优先使用站点 scratch/`SLURM_TMPDIR`，在其中复制
压缩 bundle、解包运行时并暂存整个科学 job-dir；`job_command.sh` 只使用相对路径，因此不依赖上次
作业已删除的临时绝对路径。正常完成、命令失败和 HUP/INT/TERM/USR1 取消路径都走同一最终 rsync；
同步成功才删除临时目录，同步失败则保留并以 74 退出。Slurm 日志留在持久目录并排除于反向 rsync，
避免覆盖仍由 Slurm 写入的日志。submit-host 与 compute-node 挂载点不同时显式传递两侧根路径；这
解决了本机 `/scratch/shared` 与计算节点 `/store` 的不同视图。

资源层按老师限定改为单 Slurm task、8 个物理核心和 1 块 GPU。CPU LAMMPS 先从 cpuset 验证 8 个
不同物理核，再显式声明本地 Open MPI slots、启动 8 ranks x 1 thread 并逐 rank affinity 审计，不使用
oversubscribe。GROMACS GPU 与 LAMMPS acceleration 分开判定；当前 bundle 的 LAMMPS GPU 架构不
匹配时，生产命令明确使用 stage-local CPU 模式，但 GROMACS 仍可使用已分配 GPU。compute-node
doctor 在正式命令前检查 GPU、GROMACS CUDA、三套环境和包内 runtime。strict-shell activation、
CUDA 模块加载、早期错误日志保留和 graceful cancellation 也一并加固。当前生产使用的不可变归档是
`crosspargen-slurm-bundle-f70a428.tar`；这些 bundle/wrapper 改动与 selector、counterion、cleanup
续跑等 CrossParGen 主程序修复是两个层次，后者只是被同一不可变 bundle 一起发布。

用户指出“退出时事务式回传”本质应属于 Slurm 脚本。确认这一判断正确，并进一步明确职责边界：
`crosspargen/slurm_bundle.py` 的作用是生成并打包 `submit_crosspargen.slurm`、
`submit_crosspargen_job.sh` 和取消辅助脚本；真正的 signal trap、子进程终止、exit-time `rsync`、
同步失败保留 workspace 及同步成功后删除 workspace，全部在 batch shell 中执行。CrossParGen 的
dry2d Python 科学流程不识别服务器存储架构，也不执行 rsync。把它列为“bundle 修改”仅表示 Slurm
wrapper 是 bundle 的部署组件，不表示该职责进入了 CrossParGen 核心工作流。

最终生产验收于 2026-10-01 完成。最后的 system271/100 作业 `2011207` 在 adaptive cycle 6 得到
`E=-517208.44 kJ/mol`，仍未优于最佳 `-523904.81 kJ/mol`，连续无显著改善达到 `2/2` 后按协议
停止；completion 输出 `accepted=True`，stderr 为 0 字节，Slurm 状态为 `COMPLETED 0:0`，耗时
`12:40:26`。八个最终作业分别为 091/80 `2010524`、181/80 `2010692`、271/80 `2010694`、
361/80 `2010778`、091/100 `2010777`、181/100 `2010693`、271/100 `2011207`、361/100
`2011680`，全部由 `sacct -X` 核验为 `COMPLETED 0:0`。

随后直接对八个持久 run-dir 做统一 completion audit。每套的 `dry2d_completion_audit.json`、
`formal_annealing_audit.json`、`post_annealing_dry_qc.json`、
`annealing_energy_search_integration_audit.json`、`annealing_energy_search_post_qc.json`、
`make_membrane_crosslinked/dry_stage_complete.json` 和最终 topology bundle publication 均
`accepted=true`。八套最终候选分别精确含 80 或 100 个 XLK，发布的
`selected_dry_crosslinked_membrane.gro`、`topol.top` 和体系命名 `LIGPARGEN_FULL.ff` 均存在且
include bundle 完整；盒高全部为 10.0 nm。进一步科学门槛核验显示所有 topology grompp 返回 0、
missing parameters=0、中和验收通过、单一网络分量=1、bond/angle/piercing/planarity fail 均为 0、
最终 wrapped structure 越界原子数为 0、uniformity runtime 审计通过。至此目标中的八套 80/100
dry2d 生产任务全部成功，期间发现的 bundle 路径、scratch staging、MPI affinity、resume lineage、
counterion/topology 配对和终态发布问题均已由真实作业验证。

用户随后要求为四种 PYRIDINE 体系准备 140-crosslink dry2d Slurm 作业。已在
`Different_Degree_of_Crosslinking/{091,181,271,361}/140/` 各写入可执行的
`job_command.sh` 与 `submit_from_w000.sh`，并放入对应、经固定 SHA256 校验的
`PYRIDINE_*_LIGPARGEN_RESP.cpgpkg`。科学参数统一为 10 条 DP150 链、140 个 XLK、10.0 nm 盒高、
单 candidate、uniformity report-only、正式 topology/cleanup/annealing 和 3--10 cycle 自适应能量
搜索；资源参数为 gpu partition、1 node、1 task、8 个物理核、1 GPU、32 GB、3 天，GROMACS 使用
8 OpenMP threads，LAMMPS 明确使用 CPU 8 ranks x 1 thread。四个提交脚本均指向已完成真实生产
验证的不可变 `f70a428` bundle，不固定计算节点。所有脚本通过 `bash -n`，部署文件与临时生成稿
逐字一致；四个 cpgpkg 哈希均与脚本预期值一致。又从 w000 的 `/store/users/terry/...` 视图验证了
bundle、脚本和包均可见。此次仅准备文件，没有自动提交 Slurm 作业。

用户随后从 w000 提交了四套 XL140 作业。首次核验时，091/140 `2012132` 在 v005、181/140
`2012133` 在 v007、271/140 `2012134` 在 w000，三者均为 RUNNING；361/140 `2012135` 已提交但
因 `Resources` 暂为 PENDING。三个运行任务都已创建唯一 `/scratch/terry/CrossParGen-<JOBID>.*`
私有 workspace，使用 `f70a428` bundle，三个环境归档校验通过且 stderr 为空。271/140 已进一步
通过 compute-node GPU doctor 与 package validation，并以当前密度策略快速完成 10 条链的初始装箱；
旧 cpgpkg 的 box/packing/schema 警告仍只是已知便携元数据警告，当前版本不会继承旧盒长。

用户询问本轮为何 stdout/stderr 看似没有输出。实时核验显示 091/181/271 三个 RUNNING 作业的
Slurm `.out` 均约 6.3 KB，已经记录 bundle staging、三套环境哈希、doctor、package validation 和
10 条链装箱过程；独立 `.err` 均为 0 字节。原因是 `job_command.sh` 对 package validation 和
`dry2d-build` 都显式使用 `2>&1 | tee ...`，CrossParGen 及其子流程的 stderr 会合并进 stdout，
并同时写入任务内的 validation/console 日志；Slurm `.err` 主要只接收该合并边界之外的 wrapper
错误，因此正常运行时为空是预期行为。昂贵子阶段还会把详细输出写入各自 workdir 的日志/审计，
顶层 `.out` 在阶段内部可能短时不增长。361/140 当时仍 PENDING，未启动所以尚未创建 out/err。

进一步说明 stdout 的语义：Slurm `.out` 是操作者使用的主进度流，会依次显示 bundle/workspace
staging、环境 SHA256、doctor、package validation、逐链装箱、cleanup/geometry repair 的 `RUN ...`
命令和 piercing 统计、selector 是否找到完整解、formal annealing 每个 segment 的累计 ps、adaptive
cycle 的 heat/high-hold/cool/300-K-hold 进度、每轮能量与 no-improvement streak，以及最终
`accepted=True` 和同步回传。它能够显示“最近一个已报告/已完成的阶段边界”，但不是瞬时精确状态：
GROMACS/LAMMPS 分段运行期间的逐步输出保存在阶段目录自己的 log/stdout/stderr/audit 中，顶层通常在
一个 segment 完成后才新增摘要行，因此数分钟不增长并不表示停住。当前三套 XL140 的最后可确认
标志均为 10/10 链装箱完成；下一阶段内部运行到何处不能仅凭该最后一行过度推断。

用户继续询问如何查看 LAMMPS 实时进度。对计算节点本地可见的 workspace，最新
`make_dry_style_cleanup/intermol/log.lammps` 可直接 `tail -f`，或用 `watch` 过滤以数字开头的 thermo
行查看 Step/能量/温度等。现场核验 system271/140 作业 `2012134` 在 w000 的 8 个 lmp rank 均约
占 99.5% CPU；该轮达到 step 210002，8 MPI x 1 OMP，最终 max-force component 约 0.723，
dangerous builds=0，总 wall time 10:17，说明 LAMMPS 正常完成。需要注意此集群的 `/scratch/terry`
是节点本地：w000 看不到 v005/v007 的 workspace，w000 到这些节点的 SSH 被站点拒绝，附加只读
`srun --overlap` 也未获准。因此当前在 w000 可直接看 2012134 的 `log.lammps`；2012132/2012133
只能通过持久 Slurm stdout 看阶段边界，待退出 rsync 后在 `/store` 查看完整 stage log。此限制来自
站点访问策略，不应通过把 CrossParGen 科学流程改成服务器架构模式来绕过。

2026-10-01 再次核验 XL140 生产矩阵时，Slurm accounting 显示 181/140 `2012133`、271/140
`2012134` 和 361/140 `2012135` 均为 `COMPLETED 0:0`，耗时分别为 05:03:42、06:27:49 和
06:34:35。不能仅凭退出码认定科学流程成功，因此又读取三套持久 run-dir：每套的
`dry2d_completion_audit.json`、`formal_annealing_audit.json`、`post_annealing_dry_qc.json`、
`annealing_energy_search_integration_audit.json` 和最终 `dry_stage_complete.json` 均
`accepted=true`；最终候选分别为 `systemPYRIDINE_181_DRY2D_XL140_best_observed_energy_minimum`、
`systemPYRIDINE_271_DRY2D_XL140_best_observed_energy_minimum` 和
`systemPYRIDINE_361_DRY2D_XL140_best_observed_energy_minimum`。三个 stdout 均以
`accepted=True` 和 workspace 同步回 `/store` 结束，因此确认这三套 140-crosslink 二维干膜已完成。

091/140 `2012132` 在同一时刻仍于 v005 运行，已耗时约 11:46。其 adaptive annealing 当前处于
cycle 5 的 `phase_03_cool`，最近报告到 227.36/2000 ps；此前 heat 与 high-hold 各 segment 均
`advanced=True`、`returncode=0`，尚未看到错误。核验开始时当前会话的 `/scratch/shared` 挂载短暂
不可见，导致本地命令进程无法以仓库目录作为 cwd；改从 `/tmp` 只读 SSH 查询 w000 后取得上述权威
状态，随后用户恢复挂载。该挂载波动只影响本地查看共享目录，没有改变 Slurm 中计算节点上的作业。

用户指出 091/140 所在 GPU 性能相对较弱，因此总耗时更长可以理解。结合该任务仍持续输出
`advanced=True`、`returncode=0` 的退火分段并正常推进，当前应归类为吞吐较慢而非停滞或失败。
正式退火和 adaptive annealing 都会受 GROMACS GPU 吞吐影响；同时保留诊断边界，即节点实时负载、
分段长度和文件系统等待也可能贡献耗时差异，不能只凭 wall time 单独判定 GPU 或任务异常。

随后再次实时检查 091/140 `2012132`。作业仍在 v005 为 `RUNNING`，累计约 12:20，stderr 仍为
0 字节。日志行号确认 adaptive cycle 5 已完成，能量为 `-545864.06 kJ/mol`，未优于 cycle 4 的
当前最佳 `-547338.06 kJ/mol`，因此 `no_improvement_streak=1/2`。当前实际处于 cycle 6，而不是
cycle 5：heat、high-hold 和 cool 已全部完成，最后的 300-K hold 已推进至 903.2/1000 ps，所有已
报告 segment 均 `advanced=True`、`returncode=0`。若 cycle 6 仍无显著改善，将达到连续两轮无改善
的 `2/2` 停止条件并进入终态验收；若产生显著改善，则清零 streak 并继续后续 cycle。

091/140 `2012132` 随后完成，Slurm accounting 为 `COMPLETED 0:0`，总耗时 12:24:10，独立
stderr 为 0 字节。adaptive cycle 6 最终能量为 `-540020.81 kJ/mol`，未优于 cycle 4 的最佳值
`-547338.06 kJ/mol`，`no_improvement_streak=2/2` 后按协议正常停止。stdout 以
`accepted=True` 和 workspace 同步回 `/store` 结束；持久 run-dir 中的
`dry2d_completion_audit.json`、`formal_annealing_audit.json`、`post_annealing_dry_qc.json`、
`annealing_energy_search_integration_audit.json` 及最终 `dry_stage_complete.json` 均
`accepted=true`，最终候选为 `systemPYRIDINE_091_DRY2D_XL140_best_observed_energy_minimum`。
至此 091/181/271/361 四套 XL140 二维干膜均已完成并通过最终审计。

用户据此评价 bundle 修改较为成功。该结论有真实生产证据支持：四套不同化学体系的 XL140 作业分别
在 v005、v007 和 w000 上运行，均完成节点本地 scratch staging、不可变 bundle 校验、8 物理核资源
约束、8-rank CPU LAMMPS、GPU GROMACS、正式与自适应退火、最终科学审计以及退出时回传，最终
全部为 `COMPLETED 0:0` 且 completion audit `accepted=true`。因此当前 bundle 的部署、路径解析、
资源边界、节点本地运行和事务式回传设计已通过跨节点端到端验证；但今后科学流程增加新阶段或运行时
依赖后，仍应继续用真实作业做回归，避免把一次生产矩阵成功误解为对未来变化的永久保证。

用户要求比较 dry2d 与 bulk3d 的不合理结构循环修复。按当前实现，两者共享
`run_copolymer_cleanup()`、`_repair_to_pre_em_clean()` 和最多 `max_em_attempts` 次的 GROMACS
L-BFGS/steep/fallback 主循环，而不是两套彼此独立的算法。共同硬门槛包括 bonded 参数完整性、键长、
键角、all-bonds ring piercing、网络连通性和最终最大力；修复轮都可写入带输入/输出哈希和物理上下文
的事务式 geometry checkpoint。局部修复共同采用已诊断缺陷的几何操作、LAMMPS soft cleanup、完整
QC，以及仅在“键和穿环已干净而角度仍失败”时启用的 angle relief。

关键差别来自边界条件。dry2d 使用 `pbc_dimensions=xy`、固定 z 盒高和上下墙；在正式局部循环前先做
slab 专用 formal make-dry LAMMPS precleanup，局部 repair 默认以单 rank 运行，并在每次修复后恢复
固定 z-floor/盒高，再验证全部原子的墙面安全、Cl 数量与墙距。其 GROMACS L-BFGS/steep 使用带墙的
fixed-z MDP，必须满足 wall atomtype contract。bulk3d 使用 `pbc_dimensions=xyz`，没有墙面、z-floor
恢复或固定高度，因此跳过 slab formal make-dry precleanup；局部 soft repair 可使用全部
`lammps_ranks` 并允许几何运行失败时的串行 fallback。更重要的是，如果第一次 GROMACS L-BFGS 后
仍需修复，bulk3d 会在几何硬门槛已经干净后额外执行一次 100000-step `bulk3d_soft_npt`，用于释放
仅靠局部坐标操作无法消除的三维集体密度/体积应力；若 soft-NPT 又引入局部异常，则再次进入同一几何
修复器。dry2d 不执行这一体积松弛，因为 z 高度是不可变物理合同，只允许 xy/slab 约束下松弛。

因此可简化为：dry2d 是“墙面预检/固定盒高 -> slab soft repair -> 固定 z 带墙 EM”的闭环；bulk3d
是“全周期局部 soft repair -> 普通 3D EM -> 必要时 soft-NPT 集体应力释放 -> 再修复/EM”的闭环。
二者最后都不能靠放宽 bond、angle、piercing、connectivity 或 Fmax 门槛通过，差异只用于尊重各自的
物理边界，而不是降低科学验收标准。

用户指出三维情况下记忆中的 LAMMPS 基础修复是 soft 势 EM 加短步长 `nve/limit`，这一点正确，
并对上一段过度突出 bulk soft-NPT 的概括作出更正。当前 `nve_limit` profile 的真实顺序是：使用
`pair_style soft` 和 CG `minimize 1e-8 1e-8 10000 10000`，随后以 300 K 初速度执行
`fix relax all nve/limit 0.05`（默认 5000 steps），再做一次同参数 CG minimize 并输出结构。bulk3d
的每轮常规局部修复正是该 profile；它在 xyz 周期下可使用 `lammps_ranks` 多 rank。dry2d 的局部
缺陷修复也复用同一 `nve_limit` 骨架，但以墙面和固定 z 约束运行，当前为避免原始 slab 极端成键跨度
导致并行域分解问题而默认单 rank。

`bulk3d_soft_npt` 不是三维每轮修复的替代品或起点，而是条件性第二层恢复：只有第一次 GROMACS
L-BFGS 未通过、随后局部几何修复已重新达到 bond/angle/piercing clean 时才执行。其内部先做 soft
CG minimize，再用 `nve/limit 0.05 + Langevin` 从 300 K 预热到 1000 K 共 5000 steps，之后进行
1000 K、100 bar 的全周期 isotropic soft-NPT（当前 100000 steps），最后再 CG minimize；若它产生
局部异常，才返回常规 `nve_limit` 修复循环。因此准确的三维层次是“常规 soft-EM/nve-limit/soft-EM
局部修复”为主，“soft-NPT 集体应力释放”为满足前置门槛后的条件性补充。上一段简化流程应按此解释。

用户进一步质疑 dry2d 当前是否在不合理结构 clean-up 后直接运行 LAMMPS soft-NPT。代码核对确认
这一观察基本正确，并暴露出二维与三维顺序上的不对称。交联模板在 raw build 时会做 endpoint-anchored
UFF relaxation、端点轴旋转和 z-bounds 检查；插入 Cl 后还会运行 `pre_relaxation_qc`，计算 bond、
angle、piercing 和 membrane geometry。然而 integrated completion 当前只要求该 QC `executed=true`，
并未要求其 `accepted=true` 才允许进入 cleanup。`run_copolymer_cleanup()` 又先调用 formal make-dry
precleanup，之后才对其输出执行 `cleanup_initial` 完整 QC，并按需进入 `_repair_to_pre_em_clean()`。

formal make-dry 启动前的硬预检目前包括 wall clearance、topology/InterMol 数据完整性，以及所有
minimum-image bond 不得超过 4 A；3--4 A 的异常键被明确允许进入后续 soft-potential envelope。随后
`production_20260702` profile 的实际顺序是 soft pair CG minimize，直接创建 1000 K 速度，运行
200000 steps 的带上下墙 xy-coupled soft-NPT，再做 soft pair CG minimize。该 profile 不包含
`nve/limit` 预热。只有 soft-NPT 完成后仍未通过完整 QC，流程才进入局部
`soft-EM -> 300 K nve/limit 0.05（5000 steps）-> soft-EM` 修复，之后才做 fixed-z 带墙 GROMACS
L-BFGS/steep。

因此当前 dry2d formal soft-NPT 同时承担大尺度面积/密度松弛和前置预清理，不能说它是在“完整硬
几何门槛已经确认干净后”才启动。四套 XL140 真实任务成功说明该路径在现有样本上可工作，但从防御性
设计看，直接从一次 soft CG 最小化跳到 1000 K NPT 比 bulk3d 的 displacement-limited warming 更
激进。更保守且逻辑一致的候选顺序应是：先消费 pre-relaxation full QC；若不干净先做确定性/局部
`nve_limit` 修复；无论是否原本干净，在正式 xy-NPT 前增加 300 K `nve/limit + Langevin` 的限位
升温；确认局部几何安全后才运行长 soft-NPT。此处先完成事实核查与设计讨论，尚未修改生产算法。

用户据此确认二维和三维的“循环修复结构流程”实际并不相同，并明确要求先讨论、不急于改代码。进一步
澄清：二者共享的是底层修复原语和最终硬门槛，例如缺陷导向几何操作、soft CG、`nve/limit`、
GROMACS EM、bond/angle/piercing/connectivity/Fmax QC；不同的是这些原语的编排。dry2d 将长时间、
带墙、xy-coupled soft-NPT 前置为 formal precleanup，然后才做完整 cleanup QC，并仅在仍有局部缺陷
时调用 `nve_limit` 修复。bulk3d 则先以 `soft-EM -> nve/limit -> soft-EM` 处理局部不合理结构，
soft-NPT 只在首次 GROMACS EM 后仍需释放集体体积/压力应力且几何门槛已干净时条件触发。故不能再将
两者概括为“同一个循环只替换边界条件”；更准确的是“共享内核，但状态机和 NPT 所处位置不同”。
本轮仅记录现状与设计判断，不改变任何生产代码、参数或已有 bundle。

用户提出 dry2d 与 bulk3d 应采用相同修复顺序，并询问 soft-NPT 应前置还是后置。讨论结论倾向于
soft-NPT 后置于局部几何清理，但不能把它作为没有后验验证的最终一步。理由是 NPT 属于时间积分并会
改变全局面积或体积，不应接收仍有异常键、异常角、穿环或危险墙距的结构；另一方面 soft 非键势下的
NPT 不能代表最终真实力场平衡，并可能在盒子变化后重新引入局部缺陷，因此其输出必须再次完整 QC，
最后再由 GROMACS 真实力场 EM 收尾。

建议统一状态机为：边界/拓扑 preflight -> full geometry QC -> 必要的确定性几何修复 ->
`soft-CG -> nve/limit 限位升温 -> soft-CG` 局部循环直到 hard geometry clean -> 仅对 clean
结构执行 soft-NPT 集体应力/密度松弛 -> 再次 full QC，若退化则返回局部修复 -> GROMACS 真实
力场 L-BFGS/steep -> 最终 hard QC。若真实力场 EM 暴露仍属集体应力的问题，可在有上限的状态机中
回到 soft-NPT，但每次 NPT 前都必须重新证明 geometry clean。二维和三维只在同一 NPT stage 的物理
参数上分叉：dry2d 为固定 z、带墙、仅 xy 面积耦合；bulk3d 为 xyz 全周期、isotropic 体积耦合。
这不是两套流程，而是同一状态机的边界策略。当前仍处于设计讨论，没有修改代码。

用户建议 dry2d 的 LAMMPS 也尽量使用多核并行，若多 rank 无法运行再自动退回单核，并明确要求先
讨论、不修改脚本。现状需要区分两类阶段：正式 200000-step make-dry soft-NPT 已经消费顶层
`--lammps-ranks`，在当前 cpuset 内通过统一 rank-affinity wrapper 进行多 rank CPU MPI；仍被固定
为单 rank 的是后续按缺陷触发的局部 `soft-EM -> nve/limit -> soft-EM` 修复，因为旧设计担心原始
slab 中极端 bonded span 导致 domain decomposition 的 `Bond atom missing`。在拟议的统一顺序中，
局部修复输入会先经过更强的 full-QC/preflight，多 rank 成功概率也会提高，因此“多 rank 优先、受控
串行 fallback”是合理方向。

建议该策略完全由执行层自动完成，不增加服务器架构或并行模式选项：沿用已有 `lammps_ranks`，先从
`os.sched_getaffinity(0)`/cpuset 选取不同物理核，一 rank 一核启动；多 rank 成功且 engine health
与完整几何 QC 通过即采用。只有输入已经通过当前 full geometry preflight，且 MPI 失败签名明确属于
domain decomposition/bonded communication 时，才能从未被修改的同一输入在独立事务目录以单 rank
重试。affinity 审计失败、CPU 越出预约集合、slots 不足、Lost atoms、NaN/non-numeric、wall violation、
topology/input 错误均不得触发串行 fallback。MPI 尝试和串行尝试必须分别记录命令、输入哈希、错误
分类、engine health、输出哈希及最终采用路径；失败 MPI 的半成品不得成为 checkpoint。多 rank 浮点
归约可能不与串行结果逐字节一致，因此验收应依据相同物理输入和相同 hard QC，而不是要求坐标字节
完全相同。本轮仅形成设计原则，未修改代码、脚本或 bundle。

用户建议 dry2d 与 bulk3d 的 soft-NPT 都统一为 100000 steps。当前事实是 dry2d formal make-dry
使用 200000 steps（1 fs timestep，即 200 ps），而条件性 `bulk3d_soft_npt` 使用 100000 steps
（100 ps）。在拟议的统一状态机中，soft-NPT 的职责是局部几何已经安全后的面积/体积与集体应力
预调节，后面仍有完整 QC、真实力场 GROMACS EM 和长期正式退火，因此同样采用 100000 steps 与
该职责相符，也能降低 dry2d 预处理成本。

设计上应把 100000 steps 作为单次、可审计的统一预算，而不是暗中连续运行两个 100000-step 段恢复
成 200000 steps。100 ps 后必须执行同一套 hard QC；如结构退化则返回局部修复，如仍有明确的集体
应力问题则由有上限且有 checkpoint 的状态机决定下一动作，不能单纯靠无限延长 soft-NPT 取得通过。
实施时 `run_steps`、timestep、温压耦合和边界策略都应进入物理 provenance；从 200000 改为 100000
需要使旧的 dry2d soft-NPT 子阶段缓存失效，但不得使上游化学参数化、装箱、selector 或已完成的历史
生产结果失效。已完成的 80/100/140 结果仍按其原审计保持有效。当前仅确认设计选择，尚未修改代码或
发布新 bundle。

用户要求进一步逐步审视当前 post-crosslink bulk3d 结构修复循环。代码确认它不是固定线性流水线，而是
条件状态机。xyz 模式首先跳过 slab 专用 formal make-dry precleanup，从 `conf.gro` 或经过物理上下文
匹配的事务 checkpoint 开始；执行 full geometry QC。若初始 bond/angle/piercing 已 clean，就不运行
局部 LAMMPS，直接进入真实力场 GROMACS L-BFGS；若不 clean，才调用 `_repair_to_pre_em_clean()`。

局部修复器内部最多使用 8 个 defect-repair rounds。每轮先按诊断对 piercing 做 push-ring/fragment
几何操作，然后运行 xyz、多 rank 的 `nve_limit` profile：soft CG minimize -> 300 K
`nve/limit 0.05` 5000 steps -> soft CG minimize；之后重新做完整 QC。若仍失败，会按小规模残余长键、
穿环等诊断选择 guided recovery 并进入下一轮。外层还允许最多 3 个 angle-relief rounds，但仅当键和
穿环已经 clean、参数完整而角度仍失败时启用小步角度释放，再重新进入相同 cleanup。三维 MPI 路径
当前允许受控串行 fallback。局部修复后执行包含 counterion 数量、单一交联网络连通性和 xyz 盒语义的
fresh validation；未通过就硬失败，通过后写事务式 pre-EM geometry checkpoint。

随后进入最多 5 次真实力场 EM attempts。每次先运行 GROMACS L-BFGS；mdrun 失败或没有可用 final
QC 时尝试 steep fallback。若几何已 clean 但 Fmax 仍不合格，会进入 force fallback；最后一次 attempt
仅对规模受限的残余 piercing/bond/angle cluster 启用 residual geometry fallback。任一 attempt 同时
满足真实力场 EM、Fmax<500、bond/angle 参数完整且 fail=0、piercing=0 即退出。

若一次 EM attempt 未通过且尚未达到第 5 次上限，先对该 EM 输出再次调用局部修复器。只有在第一次
EM attempt 失败后的这个边界，xyz 模式才额外调用一次 `bulk3d_soft_npt`；调用前再次要求 geometry
clean。其实际顺序是 soft CG minimize -> 300 K `nve/limit 0.05` 加 Langevin 升至 1000 K 共
5000 steps -> 1000 K、100 bar isotropic soft-NPT 100000 steps -> soft CG minimize。NPT 后立即
full QC；若退化，再调用常规 `nve_limit` 局部修复。该结果写入 post-GROMACS geometry checkpoint，
然后进入第二次 L-BFGS。第二至第四次 EM 失败后仍会局部修复，但不会再次 soft-NPT；第五次失败则按
既定 fallback 后终止。由此得到几个精确结论：初始 clean 且首轮 L-BFGS 成功时完全不跑 LAMMPS；
初始 dirty 时首轮 EM 前跑局部 soft/nve-limit；soft-NPT 只由首轮真实力场 EM 失败触发且至多一次。
本轮仍只核查和讨论，没有修改实现。

用户询问本机是否保存了未交联的致密膜，以及其参数是否达到 LigParGen+RESP 级别，并提示重点检查
`Different_Degree_of_Crosslinking/*/100`。核查确认 091、181、271、361 四套 `/100` 运行目录均保存了
通过交联前 cleanup 验收的未交联干膜终态：
`run/package/cleanup_profiles/pre_crosslink_source/workdir/final_lbfgs.gro`，同目录有配套
`topol.top`。四份 `cleanup_profile_audit.json` 均为 `accepted=true`。这些结构不是初始随机装箱，
而是经历 first-dry 11 ns 松弛、post-EM 和 pre-crosslink cleanup 后的终态；盒高均为 10 nm，原子数
依次为 22670、25520、28370、31220。各次独立运行的最终坐标哈希不同，因此 `/80` 与 `/100` 是同一
化学体系和流程产生的独立构象副本，不应假定为逐字节相同结构。

力场审计也确认四套拓扑明确 include 各自的
`PYRIDINE_<system>_LIGPARGEN_FULL.ff/forcefield.itp`；`rtp_forcefield_reuse_audit.json` 均记录
`force_field_backend=ligpargen-full` 且 `accepted=true`，`resp_cap_audit.json` 为 `accepted=true`，
`cu_state_resp_fit_audit.json` 为 `success=true`、`production_ready=true`。最终
`copolymer_topology_audit.json` 均为 `success=true`、`grompp_returncode=0`、`missing_params=0`。
因此准确表述是：这些未交联干膜采用 LigParGen-full 的 OPLS-AA 类型/非键及成键参数层，并使用项目
已经验收的 RESP 电荷层。dry2d 专用 `crosspargen_wall_atomtypes.itp` 是运行期墙 overlay，不属于
LigParGen/RESP 分子力场本体。审计中的旧 node-local 绝对路径已经失效，但持久化结构、拓扑和力场文件
实际完整存在于共享目录；后续使用应采用共享目录中的相对/当前路径，不应复制旧审计里的 `/scratch/terry/`
路径。本轮只做文件与审计核查，没有修改程序。

用户决定采用 `Different_Degree_of_Crosslinking/181/100` 中已验收的未交联干膜作为后续试验基线。
约定原生产目录保持只读，试验应在独立目录使用其结构与拓扑 bundle 的副本；基线结构为
`run/package/cleanup_profiles/pre_crosslink_source/workdir/final_lbfgs.gro`，并必须同时携带同目录
`topol.top`、其递归引用的 `.itp` 以及 `PYRIDINE_181_LIGPARGEN_FULL.ff`，不能脱离配套拓扑仅复制
GRO。该基线包含 25520 个原子，盒子为 6.73942 x 6.73942 x 10.00000 nm，采用已验收的
LigParGen-full + RESP 参数体系。具体试验操作尚待用户下一步确定，本轮未复制文件或修改程序。

用户随后要求开展一个隔离的 system181/XL120 方法学试验：沿用正式 selector、全原子交联构建、
pdb2gmx/topology gate 和 240 个 Cl- 插入，只执行“缺陷识别与定向 push-ring/fragment 修复 ->
LAMMPS soft CG -> 300 K `nve/limit 0.05` 5000 steps -> soft CG -> 完整几何 QC -> 必要时 guided
recovery”的既有局部循环，明确禁止 soft-NPT 和 GROMACS EM。为避免污染 `/181/100` 的正式结果，
建立了独立的 `181/120_nve_limit_only_experiment` reflink 副本；源目录和基线
`final_lbfgs.gro` 保持不变。尝试让完整 `dry2d-build` 在 XL100 旧 run-dir 上改成 XL120 时，目标合同
按设计拒绝了不兼容复用，因此试验改为显式调用正式构建函数生成 XL120 输入，而没有绕过合同或修改旧
审计。

隔离构建结果为：selector 接受 120/120 条交联；全原子交联结构 32360 atoms；topology gate
`grompp_returncode=0`、`missing_params=0`；确定性插入 240 个 Cl- 后最小离墙距离为 0.253 nm，墙距
审计通过。进入局部修复前的完整 QC 为 bond fail=66、angle fail=495、piercing=59，说明该输入适合
检验没有 soft-NPT 时局部循环能否收敛。仓库新增实验入口
`crosspargen.dry2d_nve_limit_experiment`：它使用现有 `_repair_to_pre_em_clean()`，固定
`lammps_profile=nve_limit` 和每轮 5000 steps，并在审计中显式记录
`soft_npt_executed=false`、`gromacs_em_executed=false`。首轮定向 push-ring 已将 piercing 从 59
降为 0，随后 LAMMPS 循环仍在运行；最终是否通过只能以后续完整 bond/angle/piercing/wall/connectivity
审计为准，当前不提前宣称成功。

该隔离实验随后完成并得到可审计的肯定结论。第一轮严格执行 soft CG -> 300 K
`nve/limit 0.05` 5000 steps -> soft CG，将 bond fail 从 66 降为 0，并把 piercing 从 59 降至 1；
guided ring-anchor recovery 将残余 piercing 降为 0，但暂时引入 6 个异常键。guided bond squeeze 将
这些键修复为 fail=0。CrossParGen 完整 QC 此时仍发现 7 个 angle failures，因此运行一次确定性
angle-relief；该操作把 angle fail 降为 0，但再次引入 6 个异常键。第二轮使用完全相同的
soft-CG/nve-limit/soft-CG 顺序后，最终达到 bond missing=0、bond warn=0、bond fail=0、angle
missing=0、angle warn=0、angle fail=0、piercing=0、planarity hard failure=0。

最终结构包含 32600 atoms、120 个 XLK 和 240 个 Cl-；除 Cl- 外的交联网络 component_count=1、
largest_component_fraction=1.0，连通性审计通过。固定盒高仍为 10.0 nm；最小共价网络墙距
0.109 nm、最小 Cl- 墙距 0.113 nm，均高于 0.1 nm wall singularity guard，wall violation=0。
最终 GRO SHA256 为
`58aef2d1bf7c23dd24fa204512ee3f6d957d1bffec6438a567995e21b4c5aef7`。两个实际 LAMMPS 输入都
包含两次 `minimize`、`velocity all create 300.0`、`fix ... nve/limit 0.05` 和 `run 5000`，且不含
NPT/NPH；实验目录中也不存在 GROMACS `mdrun` 调用。最终
`nve_limit_only_experiment_audit.json` 为 `accepted=true`、`soft_npt_executed=false`、
`gromacs_em_executed=false`。这证明对本次 system181/DP150/10 chains/XL120 固定输入，局部循环在
不使用 soft-NPT 和 GROMACS EM 的条件下能够独立达到现有完整几何、墙面与连通性硬门槛；它是该具体
样本的方法学证据，不应外推为所有体系都必然无需 soft-NPT。

用户指出上述结论仍缺少关键的原力场验证：局部修复循环不运行 GROMACS EM 是实验自变量，但循环
终态仍必须作为只读输入接受一次 LigParGen-full + RESP GROMACS EM，才能证明静态几何门槛不是 soft
模型下的假阳性。该意见正确，因此将上一段结论收窄为“局部修复器能独立达到静态硬门槛”，并新增与
修复循环分离的 `dry2d_forcefield_em_validation`。验证器不会回调 LAMMPS、guided recovery 或
soft-NPT；它只在输入已经通过完整 geometry/wall/connectivity/counterion preflight 后运行真实力场
EM，再重新执行相同硬门槛。

第一次验证误用了 `_run_lbfgs()` 的默认普通 3D MDP。虽然该次 L-BFGS 正常收敛到
Fmax=81.567276 kJ mol^-1 nm^-1，且 bond/angle/piercing 仍为 0，但实际 processed contract 是
`pbc=xyz`、`nwall=0`，导致 z 周期穿越并产生 85 个 wall violations；因此
`forcefield_em_validation` 的 `accepted=false` 是正确的，这份输出被明确保留为错误边界条件的失败
证据，不能用于评价 dry2d 结构。该问题不来自前面的 LAMMPS：两个 LAMMPS 输入均启用 dry2d z 墙，
其终态在进入 GROMACS 前墙面审计通过。

修正后验证器直接复用正式 make-dry 的 `OPT_2D_MDP`，即 steep、`pbc=xy`、`nwall=2`、
`wall-atomtype=W W`、PME、无约束，并在 GPU 模式显式使用
`-nb gpu -pme cpu -bonded cpu -gpu_id 0`。正确验证以局部循环终态 SHA256
`58aef2d1bf7c23dd24fa204512ee3f6d957d1bffec6438a567995e21b4c5aef7` 为唯一输入；grompp 和 mdrun
均 returncode=0，steep 在 5207 steps 达到 Fmax=497.22131 kJ mol^-1 nm^-1。EM 后 bond missing/warn/
fail=0/0/0，angle missing/warn/fail=0/0/0，piercing=0，planarity hard failure=0；wall violation=0，
最小共价网络墙距 0.229 nm、最小 Cl- 墙距 0.327 nm；120 个 XLK 的非离子网络仍为一个 component、
largest_component_fraction=1.0，240 个 Cl- 数量不变。最终 GRO SHA256 为
`ad06091735d6c121911a301c58f080ddb9c8a27533f35156221f447e1ec524f4`，正确的
`forcefield_em_validation_audit.json` 为 `accepted=true`。由此才可得出完整结论：该具体 XL120 样本
不依赖 soft-NPT 也能由局部循环修复，并且修复终态能在正确 dry2d 双墙边界下通过原力场 GROMACS EM
及全部后验硬门槛。

基于这次隔离实验，用户倾向于把统一生产顺序调整为：先用缺陷导向 Python 几何操作与 LAMMPS
`soft-CG -> 300 K nve/limit -> soft-CG` 循环消除局部缺陷，再用正确边界条件下的原力场 GROMACS
EM 优化；只有该路径仍不能得到可接受结构时，才考虑 soft-NPT。该总体方向与本次证据一致，但“仍不
合理”必须按失败类型分流，不能把任何 GROMACS 失败都直接送入 NPT。

建议的精确状态机是：局部循环输出必须先满足 bond/angle/piercing/wall/connectivity 硬门槛，才允许
GROMACS EM；EM 后若 Fmax 和全部后验硬门槛通过，则直接完成，完全跳过 soft-NPT。若 EM 后重新出现
局部 bond/angle/piercing 或墙面缺陷，应以该 EM 输出返回局部修复循环，而不是直接 NPT。只有局部
几何仍 clean，但 EM 持续暴露高力、面积/体积、密度或集体应力问题时，才允许执行一次有上限、可审计
的 soft-NPT 集体松弛。NPT 前仍须通过 topology、wall、connectivity 和 core geometry preflight；
NPT 后必须再次经过局部完整 QC，必要时返回局部循环，最后再由原力场 GROMACS EM 决定验收。
dry2d 与 bulk3d 应共享这套顺序，只在 NPT 边界策略上分叉：dry2d 固定 z、带上下墙并仅耦合 xy，
bulk3d 使用 xyz 全周期体积耦合。soft-NPT 应设置次数与步数上限（当前讨论建议单次 100000 steps），
不能通过无限重复掩盖不可修复结构。本次结论来自一个 system181/XL120 样本，证明该路径可行，但并不
声称所有初始结构都一定能被局部循环或后置 soft-NPT 修复。当前仅记录设计决定，不修改生产状态机。

用户确认本次隔离实验是否等效于上述流程。准确答案是：它完整执行并验证了状态机的首条成功分支，
即 Python 缺陷导向修复 + 两轮 LAMMPS soft-CG/nve-limit/soft-CG -> 正确 dry2d 双墙原力场
GROMACS EM -> 全部后验 QC 通过，因此按拟议规则直接结束且不触发 soft-NPT。尚未在本次样本中执行或
验证的是“GROMACS 后仍失败 -> 按失败类型返回局部循环或条件触发 soft-NPT”的分支；生产状态机也
尚未据此修改。因此本次实验是该顺序成功路径的真实等效实现和证据，不等同于完整 fallback 状态机已
经实现。

在不改变上述目标的前提下，用户还要求利用 w000 当前可用资源准备 system181 厚度敏感性计算。已在
`Sensitivity_Analysis_of_Thickness` 下建立 `5.0nm`、`7.5nm`、`10.0nm`、`12.5nm`、`15.0nm`、
`17.5nm` 和 `20.0nm` 七个独立目录；每个目录包含同一份已校验的
`PYRIDINE_181_LIGPARGEN_RESP.cpgpkg`、`job_command.sh` 和 `submit_from_w000.sh`。所有任务固定
10 chains、DP150、XL120、8 CPUs，并使用当前已验证的 Slurm bundle；服务器差异仍完全由提交脚本
负责，CrossParGen 不新增架构选择选项。提交的 Slurm job IDs 依次为 2012869--2012875；首次检查时
前五个正在运行，17.5/20.0 nm 两个等待资源，尚未发现 Slurm 级失败。

厚度敏感性中的 5.0 nm 任务随后在 first-dry 退火之前退出。初始装箱、LAMMPS 局部修复、墙面检查和
穿环检查均已完成；最终 pre-EM 审计为 bond fail=0、piercing=0、wall violation=0，但仍有 10 个
angle failures（最大偏差 78.0569 degrees），因此 `pre_em_geometry_repair_failed_current_full_qc` 是
合理的硬失败，而不是应被忽略的筛选结果。进一步检查三轮 angle-relief 审计发现每轮都错误地报告
`initial_bad_count=0`，坐标没有发生有效变化。

根因是 topology 生命周期不一致：完整 QC 使用按分子数展开的 `topol_qc_expanded.top`，其中包含 10 条
链和 48000 个角；但 `_legacy_cleanup_topology` 上下文退出后会恢复生产用的 `topol.top`，随后
`_run_pre_em_angle_relief()` 又固定读取这个未展开的单分子拓扑。于是 5.0 nm 体系真实存在的多链坏角
对修复器不可见，三轮循环成为无效空转。使用完全相同的失败 GRO、仅把 `--top` 改为
`topol_qc_expanded.top` 的只读诊断立即检测到 20 个超阈值角，并将其降至 6 个；完整后验 QC 中 angle
fail 降为 0。该操作会暂时引入可由下一轮 soft cleanup 处理的 bond failures，符合现有“角度修复后
重新进入 LAMMPS 局部修复”的状态机。

修复保持最小范围：pre-EM angle relief 在工作目录存在 `topol_qc_expanded.top` 时显式使用它，否则
保留旧的 `topol.top` fallback；审计新增实际 topology 路径。生产 topology、力场、QC 阈值、墙策略和
修复顺序均不改变。新增回归测试用同时存在的生产拓扑和展开拓扑确认命令必须选择展开拓扑，并确认
审计记录该路径。5.0 nm 原 run-dir 中已完成的装箱和局部修复产物应由自动恢复逻辑验证后继续使用，
不应删除 run-dir 或从头重新装箱。

上述修复通过针对性测试 57 passed、3 skipped 和完整测试 612 passed、8 skipped；`compileall` 与
`git diff --check` 同时通过。代码提交为 `0704f60`（`Use expanded topology for angle relief`）并已
推送。随后从干净的该提交生成 `crosspargen-slurm-bundle-0704f60.tar`；bundle manifest 的完整提交为
`0704f60d887005bdf2ce301a5737023158256b79`、`tracked_worktree_dirty=false`，main/QM/LAMMPS 三个环境
归档的 SHA256 均验证通过。七个厚度敏感性提交脚本均更新为该不可变 release 路径，但已在运行的旧
作业不会受脚本更新影响。

5.0 nm 使用原有持久 run-dir 重新提交为 Slurm job `2012919`，没有删除现有装箱或修复结果，也没有
使用新的 run-dir。提交后状态为 `PENDING (Priority)`，工作目录和 stdout/stderr 均指向原 5.0 nm
持久目录；因此目前只能确认代码、bundle 与提交边界正确，生产级续跑是否越过原 angle-relief 失败点
必须等作业实际获得 GPU 资源后由新审计确认，不能在 pending 阶段提前宣称成功。

用户询问为何其他厚度没有同样失败。日志对比显示，7.5、10.0、12.5、15.0 和 17.5 nm 均已越过
pre-EM 完整几何门槛并启动 first-dry 11 ns annealing，因此它们并未以旧的 angle-relief 成功修复同类
问题，而是各自的装箱与第一轮局部 cleanup 后没有留下“bond/piercing 已清零、仅 angle 仍硬失败”的
状态，未触发有缺陷的角度专用分支。5.0 nm 的路径更复杂：soft cleanup 后仍出现 piercing，经过 squeeze/
anchor/restart 后 piercing 和 bond 最终清零，但留下 10 个 angle failures，才进入 angle-relief 并暴露
其读取未展开单分子 topology 的潜伏错误。

因此不能据此断言 5.0 nm 物理上不可行，也不能断言较厚膜不受该代码缺陷影响。厚度变化会改变 z 约束、
XY 盒长、初始刚体放置和局部修复轨迹；即使随机种子相同，产生的具体几何问题也不同。旧缺陷是条件触发
的：只有前序修复恰好收敛到 angle-only residual 时才会显现。修复展开 topology 后，所有厚度今后都会
在需要该分支时处理完整的 10-chain 角集合。

用户确认此次是否需要同时修改 CrossParGen 与 Slurm bundle。两者均已完成：运行源码修复提交是
`0704f60`，随后从该干净提交生成并校验 `server-releases/0704f60/crosspargen-slurm-bundle`。bundle
不是另一套独立实现，而是包含该 CrossParGen 源码快照及三个运行环境的不可变部署产物；因此只修改
仓库源码而继续使用旧 `f70a428` bundle 不会生效。厚度敏感性提交脚本已指向新 release，5.0 nm 续跑
任务 `2012919` 也使用该 bundle。其后的提交只追加讨论文档，不改变运行代码或环境，无需再次生成
2.5 GB bundle。

用户询问再次提交 5.0 nm 是否还需要安装。当前厚度目录的 `submit_from_w000.sh` 已明确指向
`server-releases/0704f60/crosspargen-slurm-bundle`；该 portable bundle 已在共享目录展开，提交包装器
会把 bundle 和三个压缩环境复制到作业私有临时目录并在计算节点自动解包，因此不需要在 w000 或各个
计算节点另行执行 `pip install`/Conda 安装。已经存在的新版续跑任务 `2012919` 当前仍为
`PENDING (Priority)`；在它存在时不应再次向同一个 run-dir 提交重复任务。若以后取消该任务再运行同一
提交脚本，新任务仍会使用 `0704f60` bundle。

用户确认新版 bundle 是否改动了其他已跑通部分。对 `f70a428..0704f60` 做文件级核对后，既有生产
路径中只有 `crosspargen/pe_aromatic_cleanup.py` 的 8 行 angle-relief topology 选择与审计记录发生
变化；Slurm staging/transactional rsync、环境激活、GROMACS、LAMMPS launch/affinity、selector、
counterion、topology bundle、正式退火和自动续跑实现均未修改。期间新增的
`dry2d_nve_limit_experiment.py` 与 `dry2d_forcefield_em_validation.py` 是显式调用的隔离验证工具，不会被
正常 `dry2d-build` 自动执行；其余差异为测试和讨论文档。

新 bundle 对三个 Conda 环境重新执行了 conda-pack，因此压缩归档的字节 SHA256/size 因重新打包元数据
而不同，不能把归档字节不等同解释为环境功能被修改。本轮没有安装、升级或删除环境包；三个新归档均
通过自身 manifest SHA256 校验，完整 612-test 回归也通过。故合理结论是“保留并重新打包已验证环境，
仅修复被 5.0 nm 暴露的条件分支”，而不是声称 2.5 GB bundle 与旧 tar 在字节层面完全相同。

用户把讨论重新转回 CrossParGen 的生产结构修复状态机，并确认此前修改倾向是否仍被保留。此前达成的
方向仍是：dry2d 与 bulk3d 共用“缺陷识别 -> 定向 Python 几何修复 -> LAMMPS soft-CG minimize ->
300 K `nve/limit 0.05` 5000 steps -> 再次 soft-CG minimize -> 完整 bond/angle/piercing/wall/
connectivity QC”的局部循环；局部硬门槛通过后，必须用原 LigParGen-full + RESP 力场执行 GROMACS EM
并再次完成全部后验 QC。若 EM 重新暴露局部 bond/angle/piercing/wall 缺陷，应回到局部修复循环；仅当
局部几何保持 clean、但仍存在高力、密度/面积/体积或集体应力问题时，才允许执行一次有上限且可审计的
soft-NPT，当前倾向为 100000 steps。

soft-NPT 因而是后置条件 fallback，不是默认前置步骤；其后仍须返回完整局部 QC 和原力场 GROMACS EM。
dry2d 与 bulk3d 的顺序相同，只允许边界条件分叉：dry2d 固定 z、带墙且仅耦合 xy，bulk3d 使用 xyz
全周期体积耦合。LAMMPS 多核 MPI 应优先使用，只有已验证 affinity 正常后遇到允许串行回退的模拟运行
故障才可退回单 rank；资源/affinity 错误不能被串行回退掩盖。上述顺序已有 system181/XL120 隔离成功
分支的实验证据，但尚未整体替换生产状态机，下一步代码修改应以该边界为准。

用户要求在正式改写生产结构修复状态机前，以 system181/XL120 已验证的隔离流程继续检查 system091、
system271 和 system361。需要澄清的是，system181 的这项验证是在开发主机 `u002` 本机完成的，使用本机
`xpoly-gpu` 和 `xpoly-lammps` 环境，没有经由 w000、Slurm 或 portable bundle；本轮三套验证也保持
相同执行位置和软件环境，避免把调度与 bundle 差异混入算法比较。

本轮没有修改生产状态机，也没有覆盖 `Different_Degree_of_Crosslinking/{091,271,361}/100` 中的既有
结果。每套体系都从对应 `/100` 目录建立独立的 `120_nve_limit_only_experiment` 副本，然后用正式
selector、全原子构建、topology gate 和 counterion lifecycle 生成 10 chains、DP150、XL120、240 个
Cl-、10.0 nm 盒高的可审计输入。三套 topology gate 均通过，GROMACS `grompp` return code 为 0，
missing bonded parameters 为 0，counterion 数量均为 240。局部循环的初始硬缺陷分别为：091 bond
fail=84、angle fail=465、piercing=80；271 bond fail=65、angle fail=465、piercing=84；361 bond
fail=32、angle fail=448、piercing=65。

三套随后均执行与 181 相同的隔离算法：缺陷导向 Python 修复 -> LAMMPS soft-CG -> 300 K
`nve/limit 0.05` 5000 steps -> soft-CG -> 完整 QC，且明确不执行 soft-NPT。091 和 271 各用了两轮
（第二轮处理角度残差），361 用一轮。三套局部终态均 `accepted=true`、`soft_npt_executed=false`，
并达到 bond fail=0、angle fail=0、piercing=0、missing parameters=0、wall violation=0、单一共价网络、
120 个 XLK、240 个 Cl-。具体审计分别位于
`Different_Degree_of_Crosslinking/<system>/120_nve_limit_only_experiment/nve_limit_only_repair/`
`nve_limit_only_experiment_audit.json`。

局部循环通过后，三套均继续使用各自原始 LigParGen-full + RESP 拓扑、`pbc=xy` 和正式 GROMACS 双墙
合同执行 GPU 非键合的 steep EM；命令明确采用 `-ntmpi 1 -ntomp 8 -nb gpu -pme cpu -bonded cpu`。
三套 `grompp` 和 `mdrun` return code 都为 0，GPU 均实际使用，Fmax 分别为 091 489.83365、271
462.40393、361 428.66406 kJ mol^-1 nm^-1；墙、counterion 数量和单一连通网络终检也全部通过。

然而原力场 EM 的几何后验结果具有体系差异。361 完整通过：bond fail=0、angle fail=0、piercing=0、
wall violation=0，最终 `forcefield_em_validation_audit.json` 为 `accepted=true`。091 和 271 均在 EM 后
新出现 7 个 XLK 长键和 1 个穿环，最大 bond deviation 分别为 1.393569 和 1.394318 A；两者 angle
fail 仍为 0、wall violation=0、240 个 Cl- 和单一网络保持不变，因此整体审计按硬门槛正确记录为
`accepted=false`。这不是 GROMACS 启动、GPU、墙、拓扑或连通性失败，而是原力场优化重新暴露出的
局部交联剂几何失败。

这组三体系证据修正了仅凭 181 成功样本可能产生的过度外推：Python + soft-CG/nve-limit 局部循环在
091、181、271、361 四类样本上都能清除输入几何缺陷，但原力场 GROMACS EM 后只有 181 和 361 保持
全部硬门槛通过；091 和 271 需要按先前约定从 EM 输出返回局部定向修复，再决定是否仍有资格触发后置
soft-NPT。由此进一步确认 GROMACS EM 与 EM 后完整 QC 不能省略，也不应在局部循环通过后直接宣布
生产结构完成；soft-NPT 仍应是有条件 fallback，而不能用来掩盖明确的局部长键或穿环。

用户进一步询问“局部修复循环”具体怎样修。当前隔离实验中的实际顺序不是盲目重复动力学，而是按
QC 诊断分流：先用展开 topology 检查 bond、angle、ring piercing 和 planarity；若存在穿环，先把被
穿过的芳环作为局部刚体沿脱离穿刺键的方向移动，而不是任意移动整条链。进入 LAMMPS 前再修复局部长键
和周期映像，使危险 bonded extent 可被引擎安全处理。随后使用原 bonded 项、`pair_style soft`（A=20、
cutoff=2.5 A）和 dry2d WCA 双墙，依次执行 CG minimize、300 K `nve/limit 0.05` 5000 steps、第二次
CG minimize；该阶段固定盒子，不含 barostat 或 soft-NPT。

每次 soft 阶段后立即重新做完整 QC。若只剩少量长/短键，则依据 bond QC 清单用不超过 0.20 A 的小步
局部 squeeze；若只剩少量穿环，则把对应 ring anchor 放到穿刺键外侧，再逐轮修复这一移动引入的局部
键长；两类问题并存时先 squeeze bond，再移动 ring anchor。若 bond 和 piercing 已清零但仍有 angle
硬失败，则用展开 topology 对坏角相邻原子做最大 0.025 A 的衰减小步 angle relief，然后重新进入完整
soft-CG/nve-limit/soft-CG 循环，而不是只相信几何移动后的瞬时结果。局部循环只有在 missing bond/angle
parameters、bond fail、angle fail、piercing 和 planarity failure 全部为 0 时才可退出；外层还必须再
验证 dry2d 墙、盒高、counterion 数量和单一共价网络。

这个循环的目的只是把拓扑上已确定的结构从不合理几何中解缠并缓慢解除重叠，不是替代真实力场优化。
因此其 clean 终态必须继续接受 LigParGen-full + RESP GROMACS EM 和 EM 后完整 QC。091/271 的结果表明
原力场 EM 可以重新产生局部长键和穿环；拟议生产状态机应把这种 EM 输出送回同一局部循环。只有局部
几何保持 clean 而问题属于集体应力/密度/面积或体积松弛时，才考虑后置、有上限的 soft-NPT。

用户确认刚完成的四体系实验是否实际使用了上述局部修复方法。答案是肯定的：091、181、271、361 均
真实执行了缺陷诊断、穿环定向移动、LAMMPS 前局部长键/周期映像整理、soft-CG、300 K
`nve/limit 0.05` 5000 steps、第二次 soft-CG、残余 guided recovery、必要的 angle relief 与完整后验
QC；对应 LAMMPS 修复轮数分别为 2、5、2、1，且四者均明确 `soft_npt_executed=false` 并在局部终态
达到 geometry clean。随后四者也都接受了独立的原力场 GROMACS EM 终检。

但这次隔离工具刻意只验证“局部循环 -> 一次原力场 EM -> 后验审计”这一边界：181、361 的 EM 后
终态通过，091、271 的 EM 后重新出现 7 个长键和 1 个穿环时，工具按硬门槛记录 `accepted=false` 后
退出，并没有自动把该 EM 输出送回局部循环。因此已经真实验证的是局部循环和终检能够发现回归缺陷；
尚未实现和验证的是拟议生产状态机中的“EM 局部失败 -> 自动回到局部修复 -> 再次 EM”，以及只有集体
应力问题才触发后置 soft-NPT 的完整 fallback 分支。

用户据此追问“是否还没有做完局部修复”。需要区分两个完成状态：四套体系的首轮局部修复均已完成，
因为它们在进入 GROMACS 前都真实达到 bond fail=0、angle fail=0、piercing=0 和其余局部硬门槛通过；
181 与 361 在原力场 EM 后仍保持 clean，因此其本次端到端修复实验也已完成。091 与 271 则只完成了
EM 前局部修复，原力场 EM 各重新产生 7 个长键和 1 个穿环，尚未把该 EM 输出送回第二次局部修复，
所以这两套的端到端结构修复尚未完成。准确表述不能是“四套局部修复都没做完”，也不能是“四套最终
结构都已修好”，而应是“首轮局部循环 4/4 完成，原力场终检后端到端完成 2/4”。

用户要求实际把 system091 和 system271 的第一次原力场 EM 失败输出送回局部循环，并根据结果决定
继续局部修复还是进入 soft-NPT。该验证继续采用 u002 本机隔离目录，不修改生产状态机，也不覆盖首次
实验。两套体系都仅用一轮“穿环定向移动 -> 局部长键/周期映像整理 -> soft-CG -> 300 K
`nve/limit 0.05` 5000 steps -> soft-CG -> 完整 QC”便重新达到 bond fail=0、angle fail=0、
piercing=0；墙、240 个 Cl- 和单一共价网络同时通过，且 `soft_npt_executed=false`。这证明返回局部循环
本身确实能够处理 EM 暴露出的瞬时几何缺陷。

随后两套 clean 终态再次接受相同的 LigParGen-full + RESP、dry2d 双墙 GROMACS steep EM。两次
`grompp`/`mdrun` 均 return code 0，GPU 实际使用，Fmax 分别为 091 431.01025、271 489.34311
kJ mol^-1 nm^-1；但两者又各自出现 bond fail=7、angle fail=0、piercing=1。逐原子比较确认这不是随机
的新缺陷：091 的两次 EM 均定位到同一个 `XLK 1502`、同一个 `B07 1238` 芳环和同一条
`OX6-CX11` 穿环长键，键长分别为 2.803569 和 2.799375 A（b0=1.41 A）；271 的两次 EM 均定位到
同一个 `XLK 1547` 和同一个 `N01 732` 芳环，只是穿环长键从 `OX7-CX13` 换到中心氧另一侧的
`CX12-OX7`，键长分别为 2.804318 和 2.813006 A（b0=1.41 A）。

因此 091/271 当前形成了可复现的“局部循环清零 -> 原力场 EM 在同一交联剂/芳环局部重建缺陷”循环。
这不满足后置 soft-NPT 的准入条件：残余问题是明确的局部拓扑/放置冲突，而不是局部几何保持 clean 后
仍存在的集体面积、密度或应力问题。继续盲目重复局部循环没有新增信息，直接使用 soft-NPT 则可能仅
移动或延迟暴露缺陷。下一步应核查该 XLK 的局部 bonded graph、芳环是否位于两条 C-O 支路之间，并
测试 topology-aware 的交联剂旋转/重放置或 selector 拒绝；bond 与 piercing 硬门槛不得放宽。完整
实验路径、文件哈希与逐原子证据记录在
`docs/history/dry2d_post_em_return_local_repair_20261002.md`。

在上述目标执行期间，用户另行要求核实 system181 厚度敏感性任务是否已有完成项。2026-10-02 的
Slurm 与持久 run-dir 联合检查确认：12.5 nm 已生成 `dry2d_completion_audit.json` 且
`accepted=true`，是当前唯一可以确认完整完成的厚度；5.0、7.5、10.0 和 20.0 nm 当时仍在运行。
15.0 与 17.5 nm 已退出失败，失败点均是 pinned v5 selector 的 topology-uniformity 硬约束，而不是
LAMMPS/GROMACS：15.0 nm 虽选满 120/120，17.5 nm 最佳为 119/120，但都未能同时满足 branch-index
和 maximum-unlinked-run 约束。该状态核查不改变当前 091/271 局部修复目标，也没有修改或重新提交
这些 Slurm 作业。

用户进一步明确最终结构必须由原 LigParGen-full + RESP 力场的 GROMACS EM 确认；若局部循环与
原力场 EM 持续形成重复失败，则允许用 soft-NPT 作为有上限的 fallback，但 soft-NPT 本身不能成为最终
验收。依此要求，本轮新增了隔离验证模块 `crosspargen.dry2d_soft_npt_experiment`，没有接入生产
`dry2d-build` 状态机。该工具只接受已经通过 bond/angle/piercing/wall/connectivity/counterion 硬门槛
的输入，固定 z、保留 dry2d 双墙、仅耦合 xy，使用既有 `production_20260702_npt` profile 执行
100000 steps；NPT 后若局部 QC 失败，再回到 nve/limit 局部循环，最终结果仍必须交给独立的原力场
GROMACS EM 验证器。

system091 和 system271 的真实 fallback 均使用 8 MPI ranks，affinity 审计确认 8 个不同物理核心，
没有触发串行回退。两套 100000-step soft-NPT 后立即达到 bond fail=0、angle fail=0、piercing=0，未需
追加局部修复；随后原力场双墙 GROMACS EM 均 `grompp=0`、`mdrun=0`、实际使用 GPU。091 最终
Fmax=461.51166、271 Fmax=492.91574 kJ mol^-1 nm^-1；EM 后两者均保持 bond fail=0、angle fail=0、
piercing=0、wall accepted、240 个 Cl- 和单一共价网络，最终审计均 `accepted=true`。这证明 bounded
soft-NPT 确实能够打破此前可复现的局部修复/EM 循环，而且最终成功由原力场 EM 终检确认。

但该成功伴随显著 xy 膨胀：091 从 6.14400 x 6.14400 扩大到 9.48423 x 9.48423 nm，271 从
6.75820 x 6.75820 扩大到 10.39464 x 10.39464 nm，面积分别约为输入的 2.38 和 2.37 倍；z 均保持
10.00000 nm。因此当前结果证明了几何修复能力，却尚不足以把该 soft-NPT 参数原样接入生产状态机。
正式集成前必须增加 xy 面积/密度变化合同和允许范围，并明确后续真实力场面积松弛策略；不能以过度
稀释膜为代价只追求几何 QC 通过。完整补充结果和审计哈希已写入
`docs/history/dry2d_post_em_return_local_repair_20261002.md`。

用户同时要求在当前目标之外继续定位 15.0/17.5 nm 厚度任务，并确认未完成任务是否已形成单一连通体。
两者均在 selector 方案正式接受前退出，尚未执行全原子交联、topology gate 或 Cl- 插入；现存
pre-crosslink 结构仍是 10 条独立高分子链，日志中的 120/120 或 119/120 只是不合格草案，不能称为
交联后单一连通网络。进一步审计显示候选池并不小：15.0 nm 为 37580 条、17.5 nm 为 35972 条，且
端点墙过滤未删除候选。80 次 chain-driven trials 的最佳草案分别只有 39/37 个正链对覆盖，部分链伙伴
数仅 5（硬要求为至少 40 个链对、每链至少 7 个伙伴）；随后 preserve-pair-count 和 flexible-pair-count
两种 HiGHS binary MILP 都将当前候选图与全部 branch/per-chain/sequence/max-unlinked-run/chain-pair
硬约束的联合问题判定为 infeasible。用户决定在当前目标完成后再单独处理这两个 selector 失败任务；
本轮没有放宽约束、修改其 run-dir 或重新提交作业。

用户说明 soft-NPT 导致 xy 盒长显著放大并非问题，因为后续正式模拟退火会使膜重新致密；真正必须保持的
是盒高。代码核查确认该判断与现有 dry2d 正式退火合同一致：`_write_formal_annealing_mdp()` 使用
`pcoupl=Berendsen`、`pcoupltype=semiisotropic`、xy 参考压力 100 bar、`compressibility=4.5e-5 0.0`、
`pbc=xy` 和双墙，因此 xy 可以在 11 ns 原力场退火中重新致密化，而 z 压缩率为 0、目标盒高保持不变。
相应设计结论修正为：soft-NPT 的 xy 面积变化应完整记录，但不因变化较大单独判为修复失败；fallback
边界的硬门槛是固定 z、局部完整 QC 和原力场 GROMACS EM 通过，面积/密度恢复则由随后正式退火及其
退火后 QC 证明。

用户随后要求分析 system271 的 soft-NPT 轨迹，以判断 100000 steps 是否过长以及生产中应采用多少步。
分析判据不是单看 1000 K 瞬时轨迹，因为进入 NPT 前结构已经通过局部 QC，而且正式 profile 在 NPT 后
还有一次 soft-CG；真正的判据是“截取 NPT 帧 -> 执行等价末端 soft-CG -> 用原 LigParGen-full + RESP
双墙 GROMACS steep EM -> 完整 bond/angle/piercing/wall/counterion/connectivity QC”。这样测得的是经过
给定 NPT 时长后，原力场是否仍会重新诱发此前的局部缺陷。

LAMMPS 全局 step 2613 是 NPT 起点。相对 NPT 0、387、1387 steps 的样本在 GROMACS EM 后均失败，
都重新出现 7 个 bond failures 和 1 个 piercing，仍定位到 `XLK 1547` 的 `CX12-OX7` 穿过
`N01 732` 芳环。相对 NPT 2387、7387、17387 和 100000 steps 的样本均通过，EM 后 bond=0、
angle=0、piercing=0，墙、240 个 Cl- 和单一共价网络同时通过；对应 Fmax 分别为 480.27200、
472.95642、448.34229 和 492.91574 kJ mol^-1 nm^-1。由于轨迹每 1000 steps 输出一次，当前只能把
转折定位在 `(1387, 2387]` NPT steps，不能宣称精确临界步数为 2387。

由此对 system271 的建议是：10000 steps 已有充分单体系证据，约为首次观测通过时长的四倍；若立即
作为生产 fallback 且尚未完成其他体系的轨迹分析，则先用 20000 steps 更保守。100000 steps 对 271
明显过长，但 2387 steps 只是单一随机轨迹的最早观测点，不应直接成为全局默认值。本轮只完成分析和
记录，没有修改 CrossParGen 的生产默认步数；是否统一改为 10000 或 20000，应在 091/181/361 至少
再取得可比证据后决定。完整表格写入
`docs/history/dry2d_post_em_return_local_repair_20261002.md`。

用户根据 system271 的轨迹分析决定采用分段式后置 soft-NPT：每轮固定运行 10000 steps，结束后立即
执行末端 soft-CG、完整 bond/angle/piercing/wall/counterion/connectivity 检查以及原
LigParGen-full + RESP 的 dry2d 双墙 GROMACS EM；只有原力场 EM 的 Fmax 与全部后验硬门槛同时通过，
才进入下一生产阶段。若本轮终检失败，下一轮从本轮 locally-clean soft-NPT 终态继续另外 10000
steps，而不是回到最初 200000-step precleanup，也不把原力场 EM 产生的失败坐标作为下一轮动力学
输入。这样 GROMACS EM 是独立验证分支，soft 势终态本身永远不能直接成为生产验收结果。

实现采用无新增用户选项的内部固定策略。新增
`crosspargen.dry2d_soft_npt_recovery`，按物理输入 fingerprint 建立恢复目录，每轮独立保存 soft-NPT、
原力场 EM、完整 QC 和最后原子化写入的 `completed_audit.json`；中断轮次不覆盖，恢复时从最后一个完整
轮次继续。单段运行继续使用现有 dry2d WCA 墙、固定 z、xy-coupled soft-NPT 和多 rank LAMMPS，
局部后处理也沿用请求的 `lammps_ranks`。为避免不可修复结构无限占用节点，保留旧 100000-step
one-shot fallback 的总计算预算，固定最多十个 10000-step segments；十轮仍未通过则 fail closed，
完整保留审计且不放宽任何硬门槛。

生产接入点仅限 `post_crosslink_product` 的 dry2d 清理：既有局部修复、L-BFGS/steep、force fallback
和 residual fallback 均未通过时才进入 segmented soft-NPT。pre-crosslink cleanup 不会误用单一网络/
Cl- 合同，bulk3d 原有全周期 soft-NPT 路径也不变。每轮通过后，将原力场 GROMACS EM 终态发布回
cleanup workdir，再沿用既有 final QC 和后续 formal annealing。针对性单元测试覆盖单段步数、两轮
收敛、失败轮次断点复用、100000-step 总预算硬停止，以及生产 post-crosslink 接入边界。

用户随后追问完整修复是否不只 segmented soft-NPT，并担心 soft-NPT 之前的常规局部修复是否被删除。
代码复核确认常规局部路径完整保留：pre-EM 候选先经过 fresh QC，不合格时仍调用
`_repair_to_pre_em_clean`；每次原力场 L-BFGS/steep 后若 bond/angle/piercing 回归，仍返回同一局部
循环，并保留 force fallback、residual guided recovery、盒高恢复、fresh full validation 和逐轮 geometry
checkpoint。新增 segmented soft-NPT 只位于这些既有路径全部未通过之后；每个 10000-step segment 后
若局部 QC 变脏，也仍会再次调用 `_repair_to_pre_em_clean`，再接受原力场 GROMACS EM 终检。因此它没有
替代或删除 Python 定向几何修复、soft-CG、`nve/limit`、guided recovery 或完整硬门槛。

同时需要纠正前一轮汇报可能造成的范围误解：commit `257e30c` 只完成“既有局部修复/原力场 EM 仍
失败后的后置分段 soft-NPT fallback”，并没有把整个历史 cleanup 状态机完全改排。尤其旧的 formal
make-dry 前置 soft-NPT precleanup 仍存在，当前常量仍是 200000 steps。若最终设计要求严格统一为
“局部修复 -> 原力场 EM -> 仅失败时 segmented soft-NPT”，还需要单独迁移或取消该前置 formal
soft-NPT，并为旧 run-dir 的恢复语义、缓存失效和相应回归测试做专门修改；不能把 `257e30c` 描述成
已经完成这一整套顺序重构。

用户指出此前已经明确要求 soft-NPT 后置，因此仅新增 fallback、却继续保留 post-crosslink 前置
200000-step make-dry soft-NPT 并不符合最终设计。该纠正被接受：生产状态机现改为仅针对
`post_crosslink_product` 使用 `dry2d_post_crosslink_local_first_v1` 顺序。新的交联结构从发布的
`conf.gro` 开始，先执行完整 QC；不合格则进入既有 `_repair_to_pre_em_clean`，即 Python 定向
push-ring/fragment、局部长键和 bonded-image 整理、soft-CG、300 K `nve/limit 0.05` 5000 steps、
第二次 soft-CG、guided recovery 和完整 QC。只有 fresh pre-EM validation 通过后才运行原力场
GROMACS EM；EM 后回归的局部缺陷继续返回同一局部循环。上述路径仍失败时，才进入每轮 10000 steps
的 segmented soft-NPT fallback。

旧 `_run_formal_make_dry_precleanup` helper 没有删除，因为未交联初始装箱/其它 cleanup profile 仍有其
独立物理职责；但 post-crosslink dry2d 不再调用它。resume schema 升级到 v7：没有可信下游结果时，
原 `post_crosslink_lammps_cleanup` 阶段记为 `policy_skipped/skip`，恢复边界直接落在 pre-EM 局部修复；
旧 run-dir 若已有 lineage-verified pre-EM 候选或事务式 geometry checkpoint，则记为
`superseded_pending_validation/validate_downstream_checkpoint`，通过当前完整 QC 后继续，而不重放旧的
前置 200000-step soft-NPT。已有 accepted post-cleanup terminal 仍按完整 provenance 复用。新增测试
用“调用即报错”的 fake formal precleanup 证明新 post-crosslink 路径不会前置 soft-NPT，并验证 dirty
`conf.gro` 的调用顺序严格为 `local_repair -> gromacs_em`。

用户进一步确认 post-crosslink dry2d 的常规阶段不应无限重复，并决定把外层
`局部修复 -> 原 LigParGen-full + RESP GROMACS EM` 限制为最多两次。这里的“两次”是两次完整的
外层原力场验收：第一次 EM 不通过后，允许再返回一次既有局部修复流程并执行第二次 EM；它不表示把
一次 `_repair_to_pre_em_clean` 内部的 push-ring/fragment、bonded-image、soft-CG、300 K
`nve/limit`、guided recovery 等细粒度步骤削减为两步。第二次 EM 仍不通过时，流程必须直接进入固定
10000-step 的 segmented soft-NPT，不能再由旧 `_run_force_fallback` 或
`_run_residual_geometry_fallback` 暗中增加第三次局部修复/EM。

实现将 post-crosslink dry2d cleanup policy 升级为 `dry2d_post_crosslink_local_first_v2`，固定
`POST_CROSSLINK_LOCAL_EM_ATTEMPT_LIMIT=2`。调用方原有 `max_em_attempts` 仍为兼容输入，但该路径实际
上限取 `min(requested, 2)`；pre-crosslink 和 bulk3d 继续保持各自原有次数及 fallback，不新增 CLI
选项。cleanup audit 同时记录 `requested_max_em_attempts`、`effective_max_em_attempts` 和固定策略上限，
从而使续跑与问题定位能够区分历史请求值和实际生产行为。回归测试分别覆盖“几何已干净但力不收敛”与
“EM 后仍有局部缺陷”两种情况，要求恰好两次主 EM、两次之间一次常规局部修复、旧隐藏 fallback 零调用，
之后才允许 segmented soft-NPT。

用户要求再次核查 system181 不同盒高 dry2d 生产任务。2026-10-02 02:13 CST 对共享持久目录、Slurm
队列和最新 stdout 的联合检查显示：7.5 nm（job 2012870）与 12.5 nm（job 2012872）均已生成
`dry2d_completion_audit.json` 且 `accepted=true`，包括 adaptive annealing energy search 在内的完整
工作流已经正常结束并回传。5.0 nm（job 2012919，w000）、10.0 nm（job 2012871，v005）和 20.0 nm
（job 2012875，v007）仍为 `RUNNING`；其中 10.0 nm 正在正式 11 ns 退火，日志核查时达到约
4321.3 ps，5.0 与 20.0 nm 正在 first-dry 之后的 pre-crosslink 局部清理。运行中任务尚无 completion
audit，不能提前判为完成。

15.0 nm（job 2012873）和 17.5 nm（job 2012874）已经退出且未生成 completion audit。两者仍是此前
确认的 selector 硬约束不可行：15.0 nm chain-driven 草案虽然选满 120/120，17.5 nm 最佳为 119/120，
但 topology-uniformity refinement 无法同时满足 branch-index 与 maximum-unlinked-run；后续 HiGHS
MILP 报告 infeasible。该核查没有重启、取消或修改任何厚度任务。

用户追问 15.0/17.5 nm selector 失败的物理与算法原因。并排审计确认，失败不是候选端点缺失、墙过滤
或求解器超时：两者均有 1200 个 eligible sites，墙过滤未删除候选，候选边分别为 37580 和 35972；
但相比成功的 12.5 nm 的 44911 条边，分别减少约 16.3% 和 19.9%。各体系总体积近似不变，盒高增加时
xy 缩小而链沿非周期 z 分布得更开；z 距离不能像 xy 那样周期回绕，因此 10--50 A 允许距离内的跨链
候选图按链对、序列位置和 branch index 变得更不均匀。

120 条交联的硬合同同时要求每链恰好 24 个端点、8 个 branch index 全局各 30 个且逐链每类 2--4 个、
最小序列间隔 3、最大未交联区段 12、至少覆盖 40/45 个链对、每链至少 7 个不同伙伴且每链对最多 5 条。
成功的 12.5 nm 结果实际上刚好达到链对覆盖 40 和最小伙伴数 7；7.5 nm 尚有 44 和 8 的余量。15.0
与 17.5 nm 的 80 次 chain-driven 最佳草案仅覆盖 39/37 个链对，部分链只有 5 个伙伴；15.0 虽达到
120/120，仍不是满足全部硬门槛的方案，17.5 最佳还只有 119/120。随后固定既有 pair counts 和允许
pair counts 重排的两种 HiGHS binary MILP 都返回 status 2 / infeasible，而非达到 300 秒时限。因此
仅增加随机交换迭代或重复同一 selector seed 不会解决当前候选图；需要新的 pre-crosslink 构象/候选，
或在另行科学论证后修改硬合同，不能把不合格草案直接用于交联。

用户提出更具体的物理解释：盒高增大且 z 非周期时，上方和下方高分子链可能超出最大交联距离，从而
难以互连。对实际 `pre_crosslink_source_z_canonical.gro` 的 eligible-site 坐标按 xy minimum image、
z 不回绕并使用 10--50 A 距离窗重新统计后，确认该解释成立，但不是整个体系简单分裂成两个完全断开的
部分。12.5 nm 的原始链对候选图覆盖全部 45/45 个链对，每条链可连接全部另外 9 条链；15.0 nm 只剩
41/45，最低 raw partner degree 为 7；17.5 nm 为 43/45，最低 raw degree 也为 7。15.0 nm 中链
1--3、1--6、3--4、4--6 的最近 eligible-site 距离分别约为 77.3、69.8、58.2、51.0 A，均超过
50 A；17.5 nm 中链 1--9 和 5--9 的最近距离约为 77.2 和 81.9 A，也完全不可能成为候选边。

因此盒高和非周期 z 确实直接删除了若干上下分层链对。更关键的是余量：15.0 nm 最终要求覆盖至少
40 个链对，但 raw graph 只有 41 个可用，意味着几乎每个可用链对都必须被选中；17.5 nm 的 chain 9
只有 7 个物理可达伙伴，而硬门槛也正是 7，必须全部使用。再叠加每链 24 端点、每链对最多 5 条、
branch 全局/逐链整数配额、sequence spacing 和 maximum-unlinked-run 后，虽然 raw graph 仍连通，联合
整数问题已无可行解。故用户的“距离不够”判断是重要根因；准确表述应为厚膜非周期 z 使候选网络分层、
删边并耗尽组合余量，而不是要求最上链必须直接连接最下链，也不是当前结构已经物理断成两个连通分量。

用户观察到又有一个厚度作业结束并要求核查结果。2026-10-02 02:50 CST 的 Slurm 与持久目录检查确认，
新退出的是 20.0 nm（job 2012875），但不是成功完成：没有 `dry2d_completion_audit.json`，stdout 在
selector 阶段报错并正常执行了 workspace 回传。该体系的盒子为 4.58945 x 4.58945 x 20.0 nm，候选边
进一步降至 33884；80 次 chain-driven 最佳草案只有 118/120 条交联、35/45 个正链对，chain 0 和 4
只有 5 个伙伴，chain 5 和 8 只有 6 个，且 chain 0/4/8 的端点数分别只有 23/22/23，未达到每链 24。
固定和可变 chain-pair 两种 HiGHS MILP 同样返回 infeasible。它已完成未交联膜 11 ns 松弛和预清理，
但未形成可接受 selector plan，也未进入全原子交联膜构建。此时真正完整成功的仍为 7.5 与 12.5 nm；
5.0（job 2012919）和 10.0 nm（job 2012871）仍在正式退火，Slurm 状态均为 RUNNING。

用户随后要求对 15.0、17.5 和 20.0 nm 的原 selector 失败案例做隔离实验：不使用生产默认的
10--50 A 候选距离窗，而让全部跨链端点对进入候选池，只保留既有交联数、端点唯一性、逐链端点数、
branch 配额、序列间隔、最大未交联区段、链对覆盖和伙伴数等拓扑硬门槛；若能构建，则继续使用当前
最新版的局部修复、原力场 GROMACS EM、分段 soft-NPT 后备、正式退火和最终均匀性 QC。该实验在本机
u002 隔离目录执行，不替换生产结果，也不在证据充分前改变默认策略。为此增加显式的
`selector_distance_policy=topology-only` 实验配置；审计必须写明距离仅作报告、不作候选资格条件，
以免和默认 `window` 策略混淆。

初步 selector 结果表明 15.0 和 17.5 nm 均可在拓扑硬门槛下选满 120 条交联，但方案包含大量旧距离
窗之外的端点对：15.0 nm 有 89/120 条（75 条低于 10 A、14 条高于 50 A），最大约 100.21 A；
17.5 nm 有 82/120 条（71 条低于 10 A、11 条高于 50 A），最大约 114.87 A。20.0 nm 即使将全部
648000 条跨链边交给 HiGHS MILP，固定和放开原 chain-pair counts 两种模型仍返回 infeasible；该结论
排除了候选池截断，但仍需核查联合硬约束实现，不能草率解释为纯物理不可行。

全原子构建原有 4.0 A `internal_bond_hard_limit_A` 会阻止上述极端方案；17.5 nm 在第 11 条交联处预测
约 6.50 A 的交联剂内部键。用户提出 soft 势可能修复 6.1--6.5 A 原始异常并要求实测。实现因此只给
隔离实验增加可显式关闭的构建保护，生产 API 默认仍为 4.0 A，并把该设置写入构建审计。关闭保护后，
17.5 nm 的 120 条交联全部完成全原子放置，原始最大内部键约 6.4996 A。后续常规局部循环把 pre-EM
结构修到 bond fail=0、angle fail=0、piercing=0；第一次原 LigParGen-full + RESP GROMACS L-BFGS
也正常收敛，Fmax 约 88.20，但 EM 后 fresh QC 再次发现 bond fail=14、piercing=2。因此这次实验已
证明 6.5 A 不是绝对不可修复的构建边界，同时也证明“soft 阶段曾清零”不足以判定成功：必须继续执行
第二轮局部修复和第二次原力场 EM，仍失败时才进入每段 10000 steps 的 soft-NPT 后备。是否调整生产
4.0 A 保护，必须等待该完整闭环和最终退火/均匀性证据，不能仅凭全原子构建成功就放宽。

用户进一步判断“端点约束造成的 6.1--6.5 A 交联剂内部键也许没有关系，soft 势应该能处理”，并要求
实际试验。完整闭环确认这一判断对单个该量级的原始异常成立，但不能推广成“交联距离可以完全取消”。
此前 17.5 nm 隔离方案的原始最大交联剂内部键为 6.4996 A；常规局部修复与两次原力场验收仍有回归，
但追加一段 10000-step 后置 soft-NPT、末端 soft-CG 和原 LigParGen-full + RESP GROMACS steep EM 后，
Fmax 为 447.09103 kJ mol^-1 nm^-1，最终 bond fail=0、angle fail=0、piercing=0、wall violation=0，
且共价网络为单一连通分量。因此 6.1--6.5 A 不是绝对不可修复的硬物理边界，soft 势确实可能把它带回
原力场可接受盆地；生产验收仍必须以原力场 EM 和全部后验 QC 为准。

随后审计发现需要纠正初步实验的候选图语义。最早的 15.0 和 17.5 nm topology-only 运行虽然关闭了
10--50 A 窗口并把 distance weight 设为 0，但仍继承 `candidate_pool=8000`，实际只生成 45000 条
近邻候选边；它们不是“全部跨链端点对均可选”的完整实验。上述 6.4996 A 的可修复性结论仍然有效，
但该方案不能用于判断彻底取消距离资格条件是否可行。20.0 nm 当时已有完整 648000 条跨链候选边。
为避免再次混淆，topology-only 运行现固定 `candidate_pool=0`、
`selector_candidate_graph=complete_crosschain`、`distance_weight=0.0`，并把这些字段纳入 selector plan
provenance；旧 45000-edge plan 不允许被完整图实验静默复用。完整图直接进入可分解的确定性 MILP：
先满足端点/branch/序列硬配额，再求 chain-pair coverage、partner degree 和 pair cap，最后确定性配对，
并用原有统一硬门槛重新验证；不再对 648000 条边做没有意义的局部随机交换。

真正的完整图本机实验结果如下。15.0 nm 从 648000 条边选满 120 条，所选端点距离为
18.0559--118.0749 A，均值 57.2753 A，68/120 位于旧窗外；原始最大交联剂内部键 6.7311 A。
经过 8 轮既有局部修复后，初始 bond/angle/piercing=2108/2045/116 降到 4/0/0，墙违规为 0、
240 个 Cl- 合格、共价网络单一连通，但仍有 4 条键超过硬阈值，故 fail closed。17.5 nm 所选距离为
7.7804--147.4657 A，均值 68.1094 A，73/120 位于旧窗外；原始最大内部键 8.3807 A；修复后由
2042/2131/115 降到 110/0/0，同样因 110 条残余长键硬失败。20.0 nm 完整图所选距离为
8.8516--170.5203 A，均值 63.7221 A，57/120 位于旧窗外；原始最大内部键 9.7883 A，最终仍有
181 条键失败，angle/piercing/wall 均为 0 且网络连通。

这三个完整图方案都通过 selector 拓扑硬约束和全原子构建，但没有任何一个通过 pre-EM bond 硬门槛，
因此没有科学依据启动正式 11 ns 退火或最终均匀性筛选。结论是：soft 势可以挽救个别 6.5 A 量级的
初始交联剂键，但完全忽略距离会同时引入大量空间上不相容的约束，系统级负担不能由当前有限修复循环
可靠消除。生产默认 `window` 和 4.0 A 构建保护均保持不变；后续若要改善厚膜可行性，应研究经物理
论证的放宽距离/可修复性约束，而不是无界地允许所有跨链端点对。

用户询问本轮膜是否都已制好。需要明确区分“完成 selector/全原子构建”和“得到生产合格膜”：本轮
15.0、17.5、20.0 nm 的完整 topology-only 候选图实验都能选满 120 条交联并生成全原子交联结构，
但结构修复后分别仍有 4、110、181 条键未通过硬门槛。因此三者均未进入正式退火和最终均匀性 QC，
不能称为已经制好的膜。历史受限候选池中的 17.5 nm 6.4996 A 个例只证明该量级的单个异常键可能被
soft 势修复，也不等于完整 topology-only 厚膜已经通过生产验收。

用户要求进一步检查 topology-only 完整图实验中 soft 势运行本身出了什么问题。日志核查表明三套
LAMMPS 计算均正常结束，不存在引擎崩溃：`lammps_execution.success=true`，没有 Lost atoms、NaN、
missing bond atoms、dangerous neighbor build 或非零返回码。以第 8 轮末端 CG 为例，15.0、17.5、
20.0 nm 的最终最大力分量分别降到约 0.385、0.652、0.710 kcal mol^-1 A^-1，停止原因为 energy
tolerance。soft 输入也符合预期：非键作用为 `pair_style soft`，键/角/二面角仍保留 harmonic/
multi-harmonic，流程为 soft-CG、300 K `nve/limit 0.05` 5000 steps、第二次 soft-CG，并保留
dry2d 双 WCA 墙和固定 z 盒高。

真正的数值现象是进入受挫平台而非程序失败。15.0 nm 的后几轮仍在 2--4 条 bond failures 之间变化；
17.5 nm 在约 112--120 条之间波动；20.0 nm 在约 179--187 条之间波动。最终 15.0 nm 的 4 条失败键
中 2 条位于 XLK 内部；17.5 nm 的 110 条中 86 条位于 XLK 内部；20.0 nm 的 181 条中 161 条位于
XLK 内部。典型残余 XLK C-C 键平衡长度为 1.529 A，实际约 1.90--1.94 A，超过 QC 的 0.25 A
偏差硬阈值。低净力与长键并不矛盾：大量远距离端点约束使完整网络在固定 xy/z 盒形中形成互相抵消的
键、角、二面角与非键力；CG 找到了 soft Hamiltonian 的局部低力点，但该点仍不满足逐键原力场几何
门槛。

本轮还暴露两个独立的流程/性能缺口。第一，`_repair_to_pre_em_clean()` 当前仅在 `pbc_dimensions=xyz`
时使用传入的多 rank；dry2d 被明确写成 `lammps_np=1`，所以这三套局部 soft 轮次实际是串行运行，
并非 MPI 失败后回退。它影响耗时，不解释最终几何失败。第二，segmented soft-NPT fallback 的位置晚于
pre-EM clean 硬门槛：只有局部修复先通过、进入 GROMACS EM 后仍失败，代码才会调用分段 soft-NPT；
若 8 轮局部 soft 后仍有长键，程序先抛出
`pre_em_geometry_repair_failed_current_full_qc`，分段 soft-NPT 根本没有机会运行。三个完整图目录中都没有
`segmented_soft_npt_recovery`，确认这不是 soft-NPT 运行失败，而是控制流未到达它。日志中的
`Inconsistent image flags` 警告同时存在，但前置 bonded-image 审计显示 maximum MIC bond 小于约
1.95 A、communication cutoff 为 10 A，且无 missing/Lost atoms，故不是本次主因。后续若修改代码，
应让 dry2d 局部 soft 使用已验证的多 rank affinity，并允许“局部修复预算耗尽但仍未 pre-EM clean”的
候选从最后事务检查点进入分段 soft-NPT，而不是提前终止；所有原有 QC 硬门槛仍必须保留。

用户认为残余 XLK 键约 1.90--1.94 A 在几何上仍可能修复，并提出在 soft 优化时同步优化晶胞。复核
LAMMPS 官方 `fix box/relax` 语义与仓库旧实现后确认该方向可以做隔离试验：仓库早期
`lammps_soft_relax.py` 已有 `x 1.0 y 1.0 couple xy` 的正确基本形式，但当前 InterMol `nve_limit`
路径没有接入。对 dry2d 不能使用会包含 z 的 `iso`，也不应使用代表剪切倾角的 `xy` 关键字；应保持
`boundary p p f` 和双 z 墙，只耦合调整周期 x/y 盒长。由于 soft pair 压力是临时清理 Hamiltonian 的
压力而非生产物理压力，晶胞变化必须有界，结果仍须经过固定盒 soft-CG、原 LigParGen-full + RESP
GROMACS EM 和完整 QC。

为避免先改生产流程，已给 15.0、17.5 和 20.0 nm 第 8 轮 soft 终态分别增加隔离的
`xy_box_relax_probe.input`。它们从既有 `soft_min.lammps-data` 开始，先固定盒 CG，再执行 1 atm、
`couple xy`、`vmax=1e-4`、最多 200 次迭代的等比例 xy 晶胞松弛（理论单段线性变化上限约 2%），
随后解除 `fix box/relax` 并在新晶胞下做固定盒 CG。输入使用独立输出名，不覆盖原修复结果，并打印
初末 Lx/Ly/Lz 与面积比；z 高度、非周期边界和 WCA 墙保持不变。

三份输入随后使用 `xpoly-lammps` 中的 LAMMPS 22 Jul 2025 Update 5 做了真实串行验证。验证中先发现
LAMMPS `write_data` 在当前 hybrid bonded styles 下没有把 Bond/Angle/Dihedral Coeffs 完整写入
`soft_min.lammps-data`，因此最终输入不再把该文件误当成自包含 restart。修正后的输入先读取原始
InterMol `.lmp` 以恢复全部参数，再用 `read_dump` 从第 8 轮 `soft_min.lammpstrj` 的终帧替换坐标与
盒子；三套均可正常完成，无 Lost atoms、NaN、missing bond atoms 或 dangerous builds。

15.0 nm 的 Lx/Ly 从 52.737 A 变为 53.294885 A，面积比 1.021269；fresh QC 仍为 bond fail=4、
angle fail=0、piercing=0，最大键偏差 0.31328 A。17.5 nm 从 50.093 A 变为 50.814339 A，面积比
1.029007；bond fail 从 110 降至 99，angle/piercing 仍为 0，最大键偏差 0.38383 A。20.0 nm 从
45.895 A 变为 46.638499 A，面积比 1.032662；bond fail 从 181 降至 154，angle/piercing 仍为 0，
最大键偏差 0.38772 A。三者 z 分别严格保持 150/175/200 A。该对照证明受控 xy 晶胞优化能够释放
一部分整体应力，但单个保守 box/relax 段不能替代局部修复、soft-NPT 后备或原力场 GROMACS EM，
也不能据此放宽 bond hard gate。

## 2026-10-05：晶胞松弛后回到固定晶胞局部修复

用户询问：`fix box/relax` 仅减少而未清除全部 bond fail 后，是否可以继续使用原来不优化晶胞的修复流程。结论是可以，而且应当将晶胞松弛定位为一次性的全局预处理，而不是每轮局部修复都继续放大盒子。

建议顺序为：先对 x/y 做一次受限的 `box/relax`（z 和非周期墙间距保持不变），随后冻结新的 x/y/z 盒子；对该终态重新执行完整 bond、angle、piercing、wall、连通性 QC，并按失败键定位做 guided bond recovery、bonded-image repair 或必要的 push-ring/fragment 修复；之后在固定晶胞下执行 soft CG minimize、300 K `nve/limit 0.05` 5000 步、再次 soft CG minimize，再运行完整 QC。局部硬门槛通过后，必须用 LigParGen+RESP 原力场进行 GROMACS EM 和最终 QC。按照此前讨论，`局部修复 -> GROMACS EM` 最多尝试两轮；仍不能通过时，再进入每段 10000 步、每段后检查的 soft-NPT 后备流程，而不是反复使用 `box/relax` 掩盖长键。

本次探针结果支持这种分工：15 nm 的晶胞松弛前后均剩 4 个 bond fail，适合直接做固定晶胞定向修复；17.5 nm 从 110 降到 99，20 nm 从 181 降到 154，说明晶胞松弛释放了部分全局面内应力，但大量残余缺陷仍需局部修复，若两轮后明显停滞，则应进入分段 soft-NPT 或判定该交联拓扑不可修复。所有路径继续保持 bond hard gate，不因键长接近 1.90--1.94 A 而降低验收标准。

## 2026-10-05：所有 LAMMPS 最小化阶段均启用 box/relax 的对照实验

用户提出是否可以让所有 LAMMPS 优化过程都使用 `box/relax`。需要先区分：`fix box/relax` 只对 `minimize` 有效，不能在 `nve/limit` 时间积分阶段保持激活。因此隔离探针采用 `x/y box-relax CG -> 固定当时晶胞的 300 K nve/limit 0.05（5000 步）-> x/y box-relax CG`，z 维度和两面墙保持固定；两次 CG 均使用 `couple xy`、`vmax=1e-5`，不修改生产实现。

实际结果如下：15 nm 的 x/y 从 52.737 A 增至 54.1216 A，面积增加 5.32%，bond fail 从一次性晶胞松弛方案的 4 降至 2；17.5 nm 从 50.093 A 增至 52.5035 A，面积增加 9.86%，bond fail 从 99 反而升至 115；20 nm 从 45.895 A 增至 48.3464 A，面积增加 10.97%，bond fail 从 154 略升至 156。三套 z 均严格保持 150/175/200 A，angle fail 和 piercing 均为 0，LAMMPS 无 lost atoms、NaN 或 dangerous builds。

因此，反复允许晶胞随 soft 势最小化膨胀不能替代定向局部修复：它对 15 nm 的少量残余键有帮助，却使 17.5 nm 明显回退，并以较大的面积膨胀换取不稳定的键质量变化。后续应冻结一次晶胞松弛得到的盒子，恢复原固定晶胞流程，针对失败键执行 guided/local bonded repair，再做 soft CG、固定盒 `nve/limit`、soft CG 和完整 QC；最终仍由 LigParGen+RESP 原力场 GROMACS EM 验收。全程 box/relax 探针仅保留为实验对照，不进入默认生产路径。

补充澄清：上述对照实验没有运行 soft-NPT。实际执行的是 `box/relax` 可变 x/y 晶胞的 CG 最小化、固定晶胞的 300 K `nve/limit` 5000 步、以及第二次 `box/relax` CG 最小化。`fix box/relax` 属于能量最小化时的晶胞自由度优化，不是具有温度和时间演化的 NPT 动力学；分段 soft-NPT 仍保留为固定晶胞局部修复和原力场 EM 不能消除缺陷时的后备阶段，目前尚未运行。

## 2026-10-05：面向不同膜厚的统一结构修复状态机

用户希望找到不依赖具体膜厚、对不同厚度 dry2d 体系均可使用的流程。统一性应建立在相同的阶段顺序、判据和退出条件上，而不是要求每个体系无条件运行相同数量的动力学步。建议所有厚度采用同一状态机：先做完整初始 QC；最多两轮固定晶胞的定向局部修复（guided bond / bonded image / 必要时 push-ring）与 `soft CG -> 300 K nve/limit 0.05 5000 steps -> soft CG`；达到 pre-EM 硬门槛后运行 LigParGen+RESP 原力场 GROMACS EM 并重新 QC；若固定晶胞阶段不能通过，进入 x/y 可变、z 固定且保留双墙的 soft-NPT，每次仅运行 10000 步，每段结束后固定晶胞最小化和完整 QC，累计最多 100000 步；一旦通过即停止 soft-NPT 并进入原力场 EM。若达到累计上限仍不通过，则明确判为当前交联拓扑不可修复，而不是继续无限膨胀盒子或放宽硬门槛。

该设计对 5--20 nm 等不同厚度使用完全相同的控制逻辑：薄膜可能在固定晶胞局部阶段结束，较厚且具有长程交联应力的体系可能自动进入若干 soft-NPT 分段。`box/relax` 因对不同厚度表现不一致，不作为默认生产阶段；可以保留为有面积变化上限的诊断性预处理。所有分支最终都必须通过相同的 bond、angle、piercing、wall、单一共价连通、盒高和原力场 GROMACS EM 后验 QC。

用户进一步确认：目标正是“所有厚度使用同一套状态机和硬门槛，而不是无条件执行完全相同的计算步数”。后续实现不得以膜厚数值选择不同算法、参数模板或捷径；膜厚只作为结构与盒子的物理输入。状态迁移只能由 bond、angle、piercing、wall clearance、共价连通性、盒高保持和原力场 GROMACS EM 结果触发，并在审计中记录触发条件、当前轮次、累计 soft-NPT 步数及退出原因。

## 2026-10-05：一次 box/relax 后接两轮固定晶胞局部修复的实测

按照用户提出的“先允许模拟盒子优化，再进行原局部修复”顺序，使用15、17.5、20 nm三个困难样本的一次性 x/y `box/relax` 终态作为输入，执行现有定向局部修复、固定盒 soft CG、300 K `nve/limit 0.05` 5000步、固定盒 soft CG。旧修复器内部仍配置最多8轮；本次为符合新状态机，在第二轮完整输出形成后主动停止，没有让其继续第三至第八轮。

结果如下：15 nm 从 box-relax 后4个bond fail降至第一轮3个、第二轮3个；17.5 nm从99降至第一轮92，第二轮回退到97，因此最佳检查点为第一轮；20 nm从154降至第一轮149，第二轮回退到150，因此最佳检查点同样为第一轮。对三个最佳检查点补做完整 CrossParGen QC 后，angle fail、piercing、planarity failure、wall violation均为0，共价网络均保持单一连通；唯一未通过项仍是bond fail，分别为3、92、149。所有键的最大实际长度分别为约1.804、1.915、1.892 A，没有大于2.0 A的通信危险长键。由于pre-EM bond硬门槛未通过，本次没有启动原力场GROMACS EM。

该试验说明流程前半段可作为统一状态机的一部分，但不足以覆盖不同厚度：固定盒第二轮已出现停滞或回退，继续到旧上限8轮没有依据。按照统一流程，下一状态应为分段soft-NPT。当前实现存在衔接矛盾：`dry2d_soft_npt_experiment` 要求输入已经 `accepted_geometry=true`，即bond fail必须为0；而分段soft-NPT的用途正是处理两轮局部修复后仍残留、但幅度受控且LAMMPS运行安全的bond偏差。后续应明确分离“soft-NPT运行安全入口门槛”和“最终科学接受硬门槛”：入口仍必须要求参数完整、无穿环、墙距合格、单一连通、角度/平面性合格、counterion正确，并对最大实际键长和最大参数偏差设置保守上限；soft-NPT及后续局部修复和原力场EM之后，最终验收仍严格要求bond fail=0，不得降低科学门槛。

## 2026-10-06：恢复原 soft-NPT 入口语义并完成三个厚膜隔离测试

用户纠正了上一段建议：原流程并不要求 soft-NPT 输入先达到 `bond fail=0`，也不应为本轮恢复另设
0.70--2.00 A 等新的键长入口区间。对历史提交追踪后确认，要求 `accepted_geometry=true` 的 dry2d
soft-NPT 入口是在后续 guarded experiment 中新增的，并非原始清理流程的既有判断标准。隔离实现因此恢复为：
上游 topology、wall、共价网络连通和 counterion 组成必须有效，但残余 bond failure 只记录，不阻断
soft-NPT 或原力场 GROMACS EM。最终科学接受仍严格要求原力场 EM 后 bond/angle/piercing 均为零，
wall、单一连通、counterion 和固定 z 盒高全部通过。

经再次对齐，隔离状态机为：一次受限 x/y box/relax 预处理；最多两轮固定盒局部 soft 修复；对最佳
候选实际运行 LigParGen-full + RESP 原力场 GROMACS EM；若 EM 后完整 QC 通过则采用其终态，否则从
EM 前候选进入每段 10000 steps 的 soft-NPT。每段之后最多两轮固定盒局部修复，再运行 GPU GROMACS
EM 和完整 QC；通过即停止，累计上限 100000 steps。失败的 GROMACS EM 输出不作为下一 soft-NPT
段输入，下一段从该段经局部修复后的 soft terminal 继续。所有运行位于独立实验目录，没有覆盖生产
结构；本轮代码和结果暂不提交、不推送。

首先直接检验两轮局部修复后的最佳候选。15、17.5、20 nm 的输入分别有 3、92、149 个 bond
failure，但 angle/piercing 均为零，wall、连通性和 240 个 Cl- 均合格。三套均成功通过 grompp 并
实际使用 `-ntmpi 1 -ntomp 8 -nb gpu -pme cpu -bonded cpu -gpu_id 0` 运行原力场 EM，证明残余
bond failure 不应在入口处被硬拦截。EM 后三者仍未通过：15 nm 为 bond/angle/piercing=30/0/2，
17.5 nm 为 329/4/0，20 nm 为 211/12/1，故三者均按状态机进入 soft-NPT，而不是采用这些失败的
EM 终态。

分段 soft-NPT 的最终结果为：20 nm 在第一段 10000 steps 后通过，原力场 EM 的 Fmax=493.21869，
最终 bond/angle/piercing=0/0/0，wall、单一连通、240 个 Cl- 均通过，盒子为
6.52704 x 6.52704 x 20.00000 nm；17.5 nm 在第二段通过，累计 20000 steps，Fmax=454.24527，
最终 0/0/0，盒子为 7.16105 x 7.16105 x 17.50000 nm。15 nm 跑满 10 段、累计 100000 steps
后仍未通过，因此按上限 fail closed；最后一段 Fmax=413.77176，angle/piercing=0/0，wall、连通和
counterion 均通过，只剩 1 个 bond failure。该残余键为 atom 13853--13861、B03:C566--N04:C519，
平衡长 1.529 A、实际 1.79145 A、偏差 0.26245 A，刚刚超过 0.25 A 硬阈值。15 nm 的每段 soft
terminal 都能达到 0/0/0，但原力场 EM 后残余 bond failure 从 3 降至 2，再降至 1，并在后五段稳定
为 1；这说明失败点是同一原力场残余键，而不是 LAMMPS 崩溃、穿环、墙面、连通性或 checkpoint
故障。该结果不得通过手工修改审计或放宽硬门槛伪造为成功。

## 2026-10-07：失败的原力场 EM 输出必须先修复，再进入下一段 soft-NPT

用户指出上一版隔离状态机仍有一个关键生命周期错误：每段 soft-NPT 后虽然会执行原
LigParGen-full + RESP GROMACS EM 和完整 QC，但 EM 后出现的新 bond、angle 或 piercing 异常被
直接丢弃；下一段 soft-NPT 仍从 EM 之前的 soft terminal 开始。这会让下一段看不到原力场已经暴露的
局部异常，也解释了 15 nm 案例为何同一条残余键可能长期停滞。

修正后的隔离状态机为：`10000-step soft-NPT -> 最多两轮固定盒局部修复 -> 原力场 GROMACS EM
-> 完整 QC`。若 EM 通过全部硬门槛，则采用 EM 终态并退出；若 EM 产生了可读取但几何不合格的
终态，则以该 EM 输出为输入，再执行最多两轮定向局部修复。只有修复结果仍满足双墙安全、共价网络
单一连通、Cl- 数量正确和固定 z 盒高，才登记为下一段 soft-NPT 的输入；任一运行安全条件失败都硬
停止。GROMACS 没有产生可验证终态时同样停止，不能用增加 soft-NPT 段数掩盖引擎错误。

审计中将原始 `segment_terminal_gro` 与新的 `next_segment_source_gro` 分开：前者仅代表本段
soft-NPT/局部修复终态，后者必须明确标记为 `post_forcefield_em_locally_repaired`。checkpoint 复用
同时验证后者的路径、SHA256 和运行安全状态。该修改目前仅用于隔离实验，未改变生产 CLI、bundle 或
默认工作流，也尚未提交或推送；应先在此前未通过的 15 nm 体系上真实验证效果。

隔离实测启动后，用户要求局部 LAMMPS 也优先利用多核。前五段已经按旧 dry2d 单 rank 局部修复完成，
并形成完整 checkpoint；第六段开始前安全中断。随后只给隔离 `nve_limit_only` 路径增加显式的
`parallel_dry2d_lammps` 接口，使其优先使用请求的 MPI rank 和统一 rank-affinity wrapper，并允许在
MPI 已正确绑定但 LAMMPS 因几何/域分解运行失败时回退串行。affinity 审计失败、资源越界等错误仍不
允许以串行回退掩盖。生产调用不传该开关，因此本轮没有改变正式 dry2d 默认行为；恢复时从已完成的
第五段继续，第六段未完成目录由事务恢复器归档后重做。

15 nm 真实隔离验证最终成功。前五段使用旧单 rank 局部修复形成完整 checkpoint；切换多 rank 后，
恢复器复用这五段，仅归档并重做中断的第六段。第六段 post-EM 局部修复实际使用 8 MPI ranks，affinity
审计观察到 8 个不同物理核心（CPU 0、2、4、6、8、10、12、14），无串行回退。原流程在 100000
steps 后仍残留 1 个原力场 bond failure；新反馈流程在第 7 段、累计 70000 steps 时通过原力场 EM，
证明“修复失败 EM 输出后再反馈给下一段”能够摆脱原来的停滞。

最终 LigParGen-full + RESP GROMACS EM 的 Fmax 为 488.5434 kJ mol^-1 nm^-1，EM 后
bond/angle/piercing=0/0/0。最终盒子为 7.03716 x 7.03716 x 15.00000 nm；共价网络为单一连通分量，
120 个 XLK 均有两个外部共价键，240 个 Cl- 完整；Cl- 和共价网络最小墙距分别为 0.891 和
1.992 nm，wall audit 全部通过。最终结构 SHA256 为
`9c538ddd69f23752ed58fe42038ca0c5319bcf76ea86bc555183aa3ee1859887`。本结果仍属于隔离实验：代码
未提交、未推送，生产入口与 bundle 尚未切换到该状态机。

针对状态转换、checkpoint 复用、失败修复安全门槛、显式多 rank opt-in、默认单 rank 兼容、bulk3d
边界及 cleanup fallback 的测试结果为 46 passed、1 skipped；`compileall` 和 `git diff --check` 通过。
用户同时询问正式成品位置。四套 80 条交联剂膜的 completion audit 均为 accepted=true；最终低能结构
位于 `Different_Degree_of_Crosslinking/{091,181,271,361}/80/run/package/annealing_energy_search/
best_observed_minimum.gro`，配套拓扑、wall/posre include 和体系专属 LigParGen-full 力场位于相同体系的
`run/package/formal_annealing/`。厚度系列中 5.0、7.5、10.0 和 12.5 nm 也已正式完成；15、17.5、
20 nm 仍不得与正式成品混淆，其中本轮 15 nm 只是成功通过结构修复/原力场 EM 的隔离产物。

用户据此确认该方案看来能够处理 15 nm 膜遇到的问题。当前证据支持这一判断，但结论范围应限定为本次
120 条交联剂的具体隔离构型：新反馈循环把旧流程在 100000 soft-NPT steps 后仍残留的原力场异常键
消除，并在 70000 steps 时通过全部硬门槛。它证明状态机设计有效，不等于已经证明所有随机种子、所有
15 nm 构型或其他膜厚都必然成功；生产化前仍应保持相同硬门槛和失败上限，并补充跨样本回归。

用户进一步询问是否因此所有厚度的膜都已经制备完成。需要继续严格区分结构修复隔离实验与正式膜
成品：当前 completion audit 正式 accepted 的厚度为 5.0、7.5、10.0 和 12.5 nm。15 nm 仅完成本轮
隔离结构修复和原力场 EM 验收，尚未执行正式退火、退火后结构 QC、均匀性 QC 和最终 completion
acceptance；17.5 和 20 nm 同样只有此前隔离修复/EM 证据，尚未形成正式生产成品。因此目前不能称为
所有厚度均已制备完成。

## 2026-10-08：15、17.5 和 20 nm 修复终态的隔离正式退火与后验 QC

用户要求在本机继续运行三个厚膜已完成结构修复后的阶段，并明确采用隔离运行。为避免把实验桥接
逻辑混入生产 CLI，本次在 `experiments/topology_only_selector/formal_followup_isolated_v1/` 下建立
独立 package。隔离运行器在启动计算前验证各自的 `segmented_soft_npt_recovery_audit.json` 已接受、
最终 GRO 的实际 SHA256 与审计一致、bond/angle/piercing 均为零；随后复制对应的 181 LigParGen-full
+ RESP 力场和 selector 交联摘要，写入带来源路径和哈希的 `isolated_formal_followup_contract.json`
及 `final_qc.json` 桥接审计，再调用 CrossParGen 现有正式 post-crosslink annealing 实现。原修复
实验目录保持只读，所有新轨迹、checkpoint、拓扑和 QC 均写入隔离 package。

三套体系均使用同一参数：1 个 thread-MPI rank、8 个 OpenMP 线程，GROMACS 正式动力学采用 GPU 的
nonbonded、PME 和 bonded 路径，执行完整 11 ns 温度程序；随后执行原力场 post-EM、bond/angle/
piercing、双墙与膜几何检查，以及包内 uniformity QC。结果全部接受：15 nm 的 post-EM Fmax 为
492.12848 kJ mol^-1 nm^-1、均匀性 score 为 7.80061；17.5 nm 分别为 487.30246 和 8.07800；
20 nm 分别为 485.77646 和 7.99801。三套最终 bond/angle/piercing 均为 0/0/0，formal annealing
和 post-annealing QC 均 `accepted=true`，最终 z 盒高严格为 15.0、17.5、20.0 nm。

20 nm 在约 5.29 ns 时遇到 Codex 会话服务器重启。GROMACS 进程停止，但 checkpoint 完整；同一
隔离命令从约 5292.1 ps 接续到 5519.3 ps，而非从 0 ps 重算，随后完成 11 ns。恢复时还暴露出隔离
运行器的幂等性缺口：首次复制的只读力场不能被第二次 `copytree` 覆盖。运行器已改为目标存在时逐文件
比较清单和 SHA256，完全一致则复用、不一致则硬失败。完成后再次执行 20 nm 同一命令仅用约 0.8 秒
返回，`resume_status=valid` 且 formal/post-QC 均标记复用，没有启动新的 mdrun。

最终结构、拓扑、力场、均匀性 TSV 和全部哈希汇总在
`experiments/topology_only_selector/formal_followup_isolated_v1/isolated_formal_followup_summary.json`。
本次隔离任务完成了正式 11 ns、post-EM 和后验结构/均匀性 QC，但没有执行 adaptive energy search；
因此这些结果已经是通过正式退火硬门槛的隔离成品，仍不应把它们的实验 package 冒充为原生产
run-dir 的 completion audit，也没有改动或推送生产工作流代码。

用户据此确认各个高度的膜模型看来都已经做好。按科学结果可以确认：5.0、7.5、10.0、12.5 nm
来自原生产流程的 accepted 成品；15.0、17.5、20.0 nm 已在隔离 package 中完成结构修复、原力场
EM、正式 11 ns 退火、post-EM、完整结构硬 QC 和均匀性 QC，因而也已有可用于后续研究的结构、拓扑
和力场组合。管理状态仍需区分：后三套没有执行 adaptive energy search，也没有把隔离结果回写成原
生产 run-dir 的 completion audit。若后续研究只需要正式退火并通过硬 QC 的膜模型，当前 5--20 nm
全系列已经齐备；若要求与启用 adaptive energy search 的完整生产命令完全同级，则后三套还差该阶段。

用户随后要求列出全系列的结构、拓扑和力场位置。逐项复核后，5.0、7.5、10.0、12.5 nm 的
`dry2d_completion_audit.json` 与 adaptive-search post-QC 均 accepted；推荐使用各自
`Sensitivity_Analysis_of_Thickness/<height>/run/package/annealing_energy_search/
best_observed_final_qc/` 中的 `best_observed_minimum_xy_wrapped.gro`、`topol.top` 和
`PYRIDINE_181_LIGPARGEN_FULL.ff/`，这三者是同一自包含 topology bundle。15.0、17.5、20.0 nm
的隔离 post-QC 均 accepted；推荐使用仓库内
`experiments/topology_only_selector/formal_followup_isolated_v1/<height>/package/formal_annealing/`
中的 `formal_post_em_xy_wrapped.gro`、`topol.top` 和同名 `.ff/`。所有 21 个目标文件或目录均已在
当前文件系统中确认存在；不得把较早阶段的 GRO 与其他目录的拓扑混配。

用户询问本窗口是否也曾制备 system091、181、271、361 的三维体相交联干膜模型。重新核对共享盘
真实审计后确认，不只是准备了可用于 bulk3d 的化学包：四套
`bulk3d_20chains_dp150_xlinks240_box30p654nm/package/bulk3d_completion_audit.json` 均为
`accepted=true`，`geometry_mode=periodic_3d_bulk`、`pbc_dimensions=xyz`、20 条链、DP150、240 条
交联剂，且 `remaining_required_gates=[]`。四套 accepted 终态均位于各自 package 的
`formal_bulk3d_annealing/formal_post_em.gro`，配套拓扑为同目录 `topol.top`。因此应明确回答：这些
四组三维体相交联模型确实是在本项目历史中完成并验收过的正式产物，而不是仅有输入或中间结构。

用户进一步确认这些三维模型是否由集成在 CrossParGen 内的三维构建模块生成。代码核对结果为是：
公开入口是 `crosspargen bulk3d-build`，`cmd_bulk3d_build()` 将共享构建入口切换为
`geometry_mode=periodic_3d_bulk` 后执行；专用的空间交联选择和三维均匀性验收分别位于
`crosspargen/bulk3d_selector.py` 与 `crosspargen/bulk3d_qc.py`，全周期装箱、拓扑、cleanup、正式
bulk3d 退火和 completion audit 则由 `crosspargen/dry2d_integrated.py` 中按 geometry mode 分支的
统一工作流编排。它不是仓库外脚本，也不是把二维墙模型直接套到三维：bulk3d 使用 xyz 全周期边界、
显式三维盒长且不注入 dry2d 墙类型。更准确的名称是“三维交联体相模型”，而非有上下表面的三维膜。

## 2026-10-08：确认隔离测试所得的最新交联后异常结构修复状态机

用户要求重新概括隔离测试中形成的最新流程。当前设计先对交联全原子结构、拓扑和 counterion 做墙面、
连通性、原子数及运行安全预检；隔离实验可先执行一次仅放松 xy、固定 z 盒高并保留双墙的受限
`box/relax` 预处理。随后最多进行两轮固定盒局部修复：完整识别 bond、angle 和 piercing 问题，按问题
执行 guided bond recovery、bonded-image 修复及定向 push-ring/fragment 几何操作，再依次运行
LAMMPS soft CG、300 K `nve/limit 0.05` 5000 steps、第二次 soft CG，并重新执行完整几何 QC。

局部修复后必须用 LigParGen-full + RESP 原力场执行 GROMACS EM；只有原力场 EM 终态同时满足 Fmax、
bond、angle、piercing、双墙、counterion、固定 z 盒高、交联连接和单一共价网络等全部硬门槛，结构才
被接受。若两轮局部修复与原力场 EM 仍不能通过，则进入每段 10000 steps 的 soft-NPT；soft-NPT 只
允许 xy 响应，z 盒高固定并保留墙。每段后再次执行局部修复、原力场 EM 和完整 QC，通过即退出，最多
10 段、累计 100000 steps，达到上限仍失败则 fail closed。

最新且关键的反馈规则是：如果 soft-NPT 后的原力场 GROMACS EM 能生成可读输出，但该输出出现新的长键、
角度或穿环问题，不能丢弃该 EM 终态并直接从 EM 前结构开始下一段；应先对这个 EM 输出执行局部修复。
修复后若墙面、拓扑、counterion、连通性和固定 z 等运行安全条件仍成立，就把它作为下一段 soft-NPT 的
输入。soft-NPT 的入口不要求已经达到 `bond fail=0`，否则它无法承担恢复异常共价几何的职责；但入口
必须满足不会导致引擎失控的运行安全约束，最终接受条件仍不放宽。

循环按段写入原子化 checkpoint 和审计，完整段可复用，半完成段不得冒充成功。隔离验证中，15 nm 体系
采用该 EM 输出反馈机制后在第 7 段、累计 70000 soft-NPT steps 通过原力场 EM，Fmax 为 488.5434
kJ mol^-1 nm^-1，bond/angle/piercing 为 0/0/0；17.5 nm 和 20 nm 分别在累计 20000 和 10000 steps
通过。该结果目前属于隔离实验实现和验证结论，尚未宣称已经替换 CrossParGen 生产 CLI/bundle 的默认
修复流程。

用户追问原先 15、17.5 和 20 nm 无法选出 accepted 交联方案，而当前是否已经可以，以及最关键原因。
结论是三套隔离 topology-only 完整图实验现在均能选满 120 对并通过 selector 的全部拓扑硬约束；随后
也都完成了结构修复、原力场 EM、正式 11 ns 退火和后验 QC。但原生产 selector 的准确失败含义不是
“完全没有交联对”，而是经过 10--50 A 距离过滤后的候选图中不存在同时满足 120 条交联、端点唯一性、
逐链/branch 配额、序列间隔、最大未交联区段、链对覆盖、伙伴数和链对上限的联合解。15 nm 曾有
120/120 的不合格草案，17.5 和 20 nm 最佳分别只有 119/120 和 118/120。

能够选出的最关键变化是隔离实验取消了 10--50 A 作为候选资格门槛，并固定使用包含 648000 条边的
完整跨链端点图（`candidate_pool=0`、`selector_candidate_graph=complete_crosschain`、
`distance_weight=0.0`）。厚膜中 z 非周期且链在 z 上分层，旧距离窗会删除若干关键链对并耗尽拓扑
组合余量；完整图恢复这些边后，确定性的分解 MILP 才能构造并验证满足全部拓扑硬约束的 120 对方案。
实际方案仍有大量边落在旧窗之外：15、17.5、20 nm 分别为 68、73、57 对，说明成功不是随机 seed
碰巧改善，也不是增加局部搜索迭代，而是候选图的可行域发生了实质变化。

还需区分 selector 成功和最终膜成功。完整图允许很远的端点配对，初始全原子结构因此有大量应变；
单靠 selector 改动不能得到合格膜。最近形成的一次受限 xy 预处理、两轮局部修复、分段 soft-NPT、
原力场 EM 异常终态反馈和最终正式退火，才使这些拓扑可行解进一步成为通过几何与力场硬门槛的膜。
因此“能选出”的第一原因是取消距离删边并使用完整图 MILP，“选出后还能做成膜”的关键则是新的有界
修复状态机。当前证据属于隔离实验；生产默认 10--50 A selector 尚未被宣称替换，普通生产入口若仍
使用该默认策略，三个厚度仍可能在 selector 阶段失败。

用户指出一个重要实验现象：虽然 topology-only 隔离实验采用了看似非常激进的做法，即完全取消交联
端点初始距离上下限，但最终生成的厚膜在拓扑和空间均匀性方面仍表现良好。该观察成立。15、17.5 和
20 nm 的 selector 始终保留交联数、端点唯一性、逐链与 branch 配额、序列间隔、最大未交联区段、
链对覆盖、伙伴数和链对上限等拓扑硬约束；最终正式退火后又全部通过 bond、angle、piercing、wall、
连通性和原力场检查，均匀性 score 分别约为 7.80061、8.07800 和 7.99801。

这说明初始未交联构象中的端点欧氏距离不是最终网络质量的不变量。它描述的是反应前某一瞬时构象，
而完整网络在局部几何修复、xy 面积响应、分段 soft-NPT 和 11 ns 原力场退火中可以发生显著协同重排；
拓扑均匀性硬约束则从一开始就保证交联不会集中在少数链、branch 或链对上。因此旧 10--50 A 窗口在
厚膜中可能过早删除了拓扑上必需、动力学上最终可修复的边，并把本来可形成良好终态的体系误判为无解。

不过该证据不等于“任意远距离都应无条件允许”。完整图方案的初始结构确实产生了大量异常键，并依赖
较昂贵的有界恢复过程才进入原力场可接受盆地。更合理的后续方向是将初始距离从绝对候选资格硬门槛
降为排序、代价或可修复性指标：拓扑约束保持硬条件，在拓扑可行解中优先选择预计应变较小的方案，
并由结构修复与原力场终检决定最终接受。正式替换生产策略前仍需用多个 seed/构象验证成功率、计算成本、
面积/密度恢复和最终均匀性，避免把当前三个成功样本过度推广。

## 2026-10-08：将厚膜隔离实验验证的选点与异常结构恢复状态机接入正式 dry2d

用户确认可以把隔离测试所得的完整异常结构处理流程整合进 CrossParGen 正式二维膜模块，并继续强调：
正常用户不应为不同服务器或膜厚选择额外工作流模式；`bulk3d` 不应受影响；最终科学硬门槛不得降低。
本轮因此把“策略选择”留在工作流内部，而不是增加新的必选 CLI 开关。

正式 dry2d selector 仍优先尝试原 10--50 A 距离窗。只有该候选图经过正式 selector 后不能同时满足交联
数、端点唯一性、逐链与 branch 配额、序列间隔、最大未交联区段、链对覆盖、伙伴数及链对上限时，包装
器才自动转入 `topology_only_experimental` 的完整跨链端点图。完整图继续使用固定 seed、零距离权重和
确定性分解 MILP，并重新验证同一套拓扑硬门槛。`selector_resolution_audit.json` 保存 requested/effective
policy、每次求解目录、首次失败及求解次数；`membrane_build_audit.json` 和 balance audit 同时记录实际采用
策略。窗口方案成功时只调用一次求解器，不运行 fallback；`bulk3d` 仍走原三维 selector。对用户而言仍是
同一条 `dry2d-build` 命令和一次 selector plan resolution，内部求解尝试数另行审计。

交联后 cleanup policy 升级为 `dry2d_post_crosslink_local_first_v4`。若初检已有异常，先执行最多一次
`xy_min` soft-potential `box/relax` 预处理；它只允许 x/y 等比例响应，z 盒高固定且保留双墙，并采用已
审计的多 rank LAMMPS 路径。随后最多执行两轮固定盒局部修复，局部修复仍包括 bond/angle/piercing
识别、定向 push-ring/fragment、bonded-image/guided recovery、soft CG、300 K `nve/limit 0.05`
5000 steps 和末端 soft CG。预处理或局部循环没有达到 `bond/angle/piercing=0` 不再立即在 pre-EM
边界硬失败；只要 bond/angle 参数完整、墙距、counterion、单一共价网络和固定 z 均安全，就允许原力场
GROMACS EM 尝试。最终接受条件仍要求原力场 EM 的 Fmax、bond、angle、piercing、wall、counterion、
连通性和盒子全部通过。

两次局部修复/原力场 EM 后仍未接受时，才进入每段 10000 steps、最多十段的 soft-NPT。关键反馈规则
正式接入生产代码：每段 GROMACS EM 若生成了可读但几何未通过的终态，先对该实际 EM 输出执行最多两轮
局部修复；只有修复结果再次通过参数覆盖、墙距、counterion、连通性和固定 z 运行安全门槛，才成为下一
段 soft-NPT 输入。旧逻辑从 EM 前 soft-NPT 终态继续会丢失原力场响应，本轮已删除。每段继续使用原子化
`completed_audit.json`，恢复时同时验证下一段输入路径和 SHA256；半完成目录不能成为 checkpoint。

隔离 helper 的运行安全合同也同步收紧：允许残余 bond/angle/piercing 进入有界恢复，不等于允许参数
缺失。`dry2d_forcefield_em_validation`、`dry2d_nve_limit_experiment` 和
`dry2d_soft_npt_experiment` 均显式验证 bond/angle 参数覆盖；后两者还验证 Cl 数量和固定 z。局部 LAMMPS
默认尝试多 rank，资源/affinity 问题不能以串行掩盖；仅模拟运行时失败保留既有受审计串行 fallback。

新增或扩展的回归覆盖：窗口成功时不 fallback、窗口无解时自动完整图求解、实际 link 使用 effective
policy、一次 xy box/relax 后进入 EM、预处理仍不干净时继续最多两轮固定盒修复、运行安全但几何未完全
通过时允许原力场 EM、第二次失败 EM 输出也必须修复后才进入 soft-NPT、下一段 checkpoint 绑定修复后
输出、参数/墙/连通性/counterion/固定 z 失败时 fail closed，以及 bulk3d 边界不变。针对性宽范围测试为
145 passed、1 skipped；完整测试为 639 passed、8 skipped；`compileall` 与 `git diff --check` 通过。
本轮没有启动正式制膜任务，也没有把 `experiments/topology_only_selector/formal_followup_isolated_v1/`
下的大型隔离结果纳入代码提交。

用户再次询问 5.0--20.0 nm 各厚度 system181 膜的结构、拓扑和力场位置。重新逐项检查文件系统后确认：
5.0、7.5、10.0、12.5 nm 的推荐自包含包位于
`Sensitivity_Analysis_of_Thickness/<height>nm/run/package/annealing_energy_search/best_observed_final_qc/`，
结构、拓扑和力场分别为 `best_observed_minimum_xy_wrapped.gro`、`topol.top` 和
`PYRIDINE_181_LIGPARGEN_FULL.ff/`。15.0、17.5、20.0 nm 的推荐隔离正式退火包位于仓库内
`experiments/topology_only_selector/formal_followup_isolated_v1/<height>nm/package/formal_annealing/`，
分别使用 `formal_post_em_xy_wrapped.gro`、`topol.top` 和同名 `.ff/`。本轮重新验证了七套共 21 个
目标文件或目录均存在。结构、拓扑、wall/posre include 和 `.ff` 必须按同一厚度、同一目录成套转移，
不得将低厚度 adaptive-search 结构与厚膜隔离 package 的 topology 混配。

用户询问跨服务器转移成品膜时是否需要同时提交 `posre.itp`。核对推荐成品中的 `topol.top` 后确认，
拓扑通过 `#ifdef POSRES` 条件块引用同目录的 `posre.itp`。当前未定义 `POSRES` 的 MDP 可能不会实际应用
位置限制，但自包含 topology bundle 仍必须保留声明的本地 include closure；因此转移时应把
`posre.itp` 与结构、`topol.top`、`crosspargen_wall_atomtypes.itp` 及体系 `.ff/` 目录一起复制。
不应只传 GRO、TOP 和 `.ff/` 后因当前未启用 restraint 而省略该文件。最稳妥的操作是复制推荐成品
目录整体，而不是手工挑选少量文件；这样也会保留其他可能由 topology 递归引用的 `.itp` 和审计文件。

用户检查 15.0、17.5、20.0 nm 的 `formal_post_em_xy_wrapped.gro` 后指出 z 方向存在明显真空层，
并怀疑正式退火没有采用只让 xy 各向同性伸缩的 semiisotropic 压浴。逐文件核对后确认，七套厚度的
`formal_annealing.mdp` 实际逐字节相同，SHA256 均为
`8374af0aea7ac2716f13229549c76733a8fbd3e750f56da6cd376a2d59c153b3`；它们全部采用
`pcoupl=Berendsen`、`pcoupltype=semiisotropic`、`compressibility=4.5e-5 0.0`、
`ref_p=100.0 0.0`、`pbc=xy` 和双墙。因此厚膜真空层不是正式 MDP 漏用压浴造成的。

同阶段坐标对照显示，5.0、7.5、10.0、12.5 nm 在 formal post-EM 时聚合物 z 包络分别占盒高约
90.2%、93.1%、94.7%、95.6%，没有明显宏观真空层；15.0、17.5、20.0 nm 则仅占约 63.3%、
50.0%、45.2%，实际都收缩为约 8.7--9.5 nm 厚的层。进一步沿 provenance 回溯发现，后三套在
交联后原始结构中原本仍占盒高 96.5%、97.4%、97.8%，xy 盒长约为 5.274、5.009、4.590 nm；
为修复 topology-only 长距离交联所运行的 soft-NPT 将 xy 扩大到约 7.037、7.161、6.527 nm，
总体积约增加到原来的 1.78、2.04、2.02 倍，同时聚合物 z 占据率降到 69.7%、57.3%、55.2%。
随后相同的 11 ns GROMACS 正式退火只把 xy 调整到约 6.694、7.030、6.695 nm，未恢复原始密度。

最后一个正式退火分段的压力张量表明，厚膜横向耦合压力已接近 100 bar，但主要反映收缩交联网络的
内部机械应力，而不是 z 方向空间已被填满；15 nm 甚至出现约 `Pxx=-99 bar`、`Pyy=290 bar` 的显著
横向应力不均匀。semiisotropic 压浴只调节 xy 面积且固定 z，不能单独识别膜与墙之间的真空。
因此当前真正缺口是：soft-NPT 面积膨胀没有受目标密度/面积恢复约束，最终验收也没有聚合物 robust
z 占据率、z-bin 连续占据或宏观真空层硬门槛。此前把 15--20 nm 结果称为对应厚度的完成膜不够严谨；
它们通过了局部几何、连通性和现有均匀性检查，但尚不能作为目标厚度膜的正式成品。后续修复不能通过
允许 z 盒高自由收缩来消除视觉真空，因为那只会把盒高改回约 9 nm；应约束 soft-NPT 的 xy 面积漂移，
并在固定目标盒高下增加全局厚度/空层验收，再决定是否需要物理力场下的分段面积致密化。

用户提出先不修改生产逻辑，而是继续退火 15--20 nm 的现有 formal post-EM 结构，观察相同物理力场
协议能否提高模拟盒占据率。为控制计算成本，先在全新、隔离的
`experiments/topology_only_selector/adaptive_density_probe_v1/15.0nm/` 中对 15 nm 执行一轮标准 adaptive
cycle：2 ns 从 300 K 升至 1500 K、1 ns 高温保持、2 ns 冷却至 300 K、1 ns 300 K 保持，始终采用
C-rescale semiisotropic 100 bar、固定 z 和双墙，最后执行原力场 steep EM。原 formal 目录保持只读。

该 6 ns 续退火完整成功，但没有改善目标形态。聚合物 z 占据率从输入的 63.2% 仅变为 quench-EM 后的
63.5%；xy 面积从 44.813 nm2 最终回到 44.804 nm2。高温过程中占据率曾短暂达到约 67.6%，冷却后再次
收缩。新淬火能量为 -514195.31 kJ/mol，高于原基线 -514351.84 kJ/mol，因而也没有成为新的最低能结构。
这证明在该体系上单纯重复现有 100 bar adaptive annealing 不能消除 soft-NPT 后形成的宏观真空层。

随后曾以同一隔离策略启动 17.5 nm 验证，但用户根据 15 nm 的明确负结果要求终止本轮实验。17.5 nm
只完成升温阶段首个 256 ps 分段后收到中断，进程退出码为 130；已检查没有遗留 CrossParGen、GROMACS
或 GPU 子进程。20 nm 未启动。17.5 nm 的部分 checkpoint 仅作为中断实验产物保留，不得解释为完成或
验收结果。本轮没有修改任何正式生产结构、生产审计或工作流代码。

用户进一步询问为什么 5.0--12.5 nm 能保持较高 z 占据率，而 15.0--20.0 nm 会形成真空层。审计对照
确认该分界同时对应 selector 和修复路径改变：5.0--12.5 nm 使用原 `10--50 A` 几何候选距离窗，
15.0--20.0 nm 因该候选图不能满足全部拓扑硬约束而使用 `topology_only_experimental`，并都需要进入
segmented soft-NPT 才能消除由远距离共价连接造成的异常几何。

选中交联对的反应前 z 间距给出了直接机制证据。5.0、7.5、10.0、12.5 nm 的 z-gap 中位数分别为
约 3.6、6.7、9.0、9.7 A，最大值不超过约 42.2 A，没有任何一对超过 50 A。15.0、17.5、20.0 nm
的中位数则分别约为 51.4、57.3、42.6 A，120 对交联中分别有 63、63、49 对跨越超过 50 A，最大
z-gap 达到约 116.8、147.1、169.8 A。后三套初始结构仍占满盒高，并不表示这些共价连接物理合理；
它只表示相距数纳米至十余纳米的端点尚留在各自初始层位。建立短共价键并执行几何修复后，这些连接会
把相隔很远的聚合物区域拉到一起，导致整个网络沿 z 收缩。soft-NPT 为缓解随之产生的应力和重叠，又
允许 xy 面积扩张，最终体积接近原目标体积的约 1.8--2.0 倍。

因此厚度分界不是 formal MDP 的差异，也不能简单解释为“同样十条链在大盒中原子数不足”：三套高厚度
原始结构的体积和 z 占据率本来合理。根因是较高盒子中链段按 z 分层后，有限距离候选图不再能够同时
满足当前链配额、伙伴数和覆盖等拓扑条件；完全忽略距离虽能在图论上得到 120 对，却把不可达端点变成
了正式共价约束。12.5--15 nm 只是本批固定 packing/seed/10-chain 结构发生候选图失配的区间，不应视为
普适物理临界厚度。

同一 semiisotropic 退火不能自动纠正该问题：z 被固定，压浴只调整 xy；塌缩网络的内部横向应力已经能
使耦合压力接近 100 bar，因此 barostat 没有热力学信号要求网络重新铺满 z。15 nm 追加完整 6 ns 退火后
占据率仍约 63.5%，验证了这一点。更可靠的后续方向应是保留物理可达的交联距离、改善厚膜初始链混合或
增加同密度下的链数和横向尺寸、采用分阶段局部反应/退火形成 z 贯穿网络，并限制 soft-NPT 面积漂移；
同时把 robust 聚合物 z 占据率、连续 z-bin 密度和目标体积偏差加入正式硬门槛。仅延长相同退火或允许
z 盒高收缩都不能生成真正的 15--20 nm 均匀膜。

用户指出若重新采用固定距离限制，就会再次出现无法选出足够交联对的问题，并要求寻找硬 cutoff 与完全
忽略距离之外的方法。代码核查确认当前自动 fallback 的关键缺陷是：窗口 selector 失败后，
`topology_only_experimental` 不仅使用完整候选图，还把 `distance_weight` 直接设为 0.0。因此当前算法
不是渐进放宽物理限制，而是令很近和跨越 60--170 A 的候选边在距离目标中几乎等价。

推荐将 fallback 改成三级、无需用户选择模式的内部状态机。第一层仍尝试现有物理窗口。第二层保留完整
候选图以避免求解器因候选缺失直接无解，但采用词典序/分层 MILP：在交联数、端点唯一、逐链与 branch
配额、序列间隔、最大未交联区段、链网络连通和伙伴约束保持硬约束的前提下，依次最小化最大模板应变、
超过物理优选区间的边数、最大 z-gap、总 z-gap 和总距离。也可以对候选最大距离做二分或逐级扩展，求出
满足全部拓扑约束所需的最小 cutoff，而不是一步跳到无限距离。每条边应使用实际 XLK 模板试放置后的
键长、碰撞、墙距和预测应变评分，而不是只看一个端点欧氏距离。

如果第二层证明满足当前全部拓扑配额仍必须使用不可修复的长边，则不能立即成键。第三层应转入分批动态
交联：只形成当前构象中物理可达且最能消除拓扑配额缺口的一小批边，执行固定目标体积/厚度的局部修复和
物理退火，再从新坐标重新建立接触图，循环直到 120 对。还可从未交联预退火轨迹的多个 frame 汇总动态
接触图，使某一时刻不同时出现的局部接触能在分阶段反应中使用。若动态接触图仍断开，应自动尝试新的
packing seed，或在保持密度和目标厚度时增加链数/横向面积；不能用不可达共价键伪造连通性。

作为低成本的第一项隔离实验，应先在现有 15、17.5、20 nm pre-crosslink GRO 上运行“完整候选图但
词典序最小几何代价”的 MILP，报告同一拓扑硬约束下的最小可行最大 z-gap、长边数量和模板试放置成功率。
这能区分两种情况：当前零距离权重只是选得很差，还是固定十条链的初始接触图确实无法承载全部拓扑配额。
前者可通过新求解目标直接修复；后者才需要分批反应、多帧接触图或重新 packing。最终无论采用哪条路径，
都必须在正式成键前验证模板可达性，并在成品端保留 z 占据率、连续 z-bin 和目标体积硬门槛。

用户从补救现有成品的角度提出：是否可以对已经完成正式退火、但存在明显 z 真空层的 15--20 nm
交联膜只压缩 xy，而保持目标 z 盒高不变。该方向在 GROMACS 和 LAMMPS 中都可实现，但应明确为
隔离式 salvage/验证流程，而不是一次性坐标缩放，也不能用它证明最初的 topology-only 长距离交联
在化学上合理。当前 formal post-EM 的 xy 盒长约为 6.694、7.030、6.695 nm；若以交联后原始、仍
保持高 z 占据率的盒长 5.274、5.009、4.590 nm 作为第一版保守目标，线性尺寸分别需要缩小约
21.2%、28.7%、31.4%，面积需缩小约 37.9%、49.2%、53.0%。如此大的变化不能在一步内施加。

建议采用统一的分段面积致密化状态机：每段令 x、y 使用相同因子缩小 0.5--1.0%，z 盒高和双墙
保持不变；先以 soft 势消除仿射压缩造成的局部重叠，必要时使用短 NVE/limit，再以原 LigParGen+
RESP 力场执行 GROMACS EM；随后检查 bond、angle、piercing、wall、Cl-、原子/拓扑一致性、单一
连通性、z 占据率、连续 z-bin 密度、xy 压力各向异性和目标体积偏差。每段通过后才进入下一段，
失败则回滚到上一完整 checkpoint 并做局部修复。按 1% 线性步长估算，三套分别需要约 24、34、
38 段才能接近上述目标，实际应由占据率和密度门槛提前停止，而不是机械执行固定段数。

LAMMPS 有两类实现。`fix deform` 可以对 x、y 指定确定性的 `scale/final/vel` 变化，并以
`remap x` 对原子进行随盒仿射映射，适合这类需要严格控制目标面积的补救试验；`fix box/relax`
可以在最小化中对 x、y 施加目标压力并 `couple xy`，同时用很小的 `vmax` 限制单次盒长变化，但
其停止位置由当前 soft 势压力决定，且官方文档也指出盒变最小化可能需要多轮重启。由于本体系此前
soft-NPT 正是横向膨胀的来源，第一轮隔离验证更适合使用受控 `fix deform`/显式小步仿射压缩，
而不是再次依赖 soft 势压力自动寻找面积。

GROMACS 也可以用 semiisotropic 压浴只让 xy 响应、令 z compressibility 为零，或用 MDP 的
`deform` 规定盒形变率。压力驱动方案更接近物理松弛，但现有 100 bar 退火已证明内部交联应力可使
横向平均压力接近目标而仍保留真空，因此单纯提高 `ref-p` 不够可控；过高压力还可能造成网络折叠和
穿环。更可靠的组合是由受控小步形变决定面积进度，并让每一步的 GROMACS 原力场 EM/短动力学决定
坐标是否物理可接受。

第一项实验应只复制 15 nm 成品到全新隔离目录，从 1% xy 压缩开始，原 formal 目录保持只读。
成功标准不是“盒子变小”本身，而是固定 15 nm 盒高下 z 占据率和连续密度提高、全部局部硬门槛通过，
并且解除强制形变后进行一段原力场物理退火时不会重新横向膨胀和 z 塌缩。若释放后又回到真空态，
说明当前长距离交联拓扑不能稳定支撑目标厚度，应回到 selector/分阶段成键问题，而不能把受压结构
作为正式成品。

## 2026-10-08：15 nm 膜分段 xy 致密化隔离实验及释放稳定性结论

按上述约定，只在
`experiments/topology_only_selector/xy_densification_isolated_v1/15.0nm/` 中复制 15 nm 已退火成品进行
隔离实验，原 formal 目录、正式生产结构和 CrossParGen 生产代码均未改动。用户进一步建议每次压缩后都
检查膜原子在 z 方向的范围是否扩大；本轮状态机因此在每一段都记录了膜原子的 `z_min`、`z_max`、完整
z 跨度、0.1--99.9% 稳健 z 跨度、0.25 nm 分箱占据情况和连续占据区间，而不是只检查 xy 盒长是否缩小。

首先测试了“每段 1% xy 压缩后执行 LAMMPS soft-CG/NVE-limit，再执行原力场 GROMACS EM”的方案。
LAMMPS 本身正常结束，8 个 MPI rank 亲和性检查通过，没有 Lost atoms；但全局 soft 势松弛把已经通过
正式退火的局部构象破坏。第一段后 z 跨度由 9.490 nm 降至 9.108 nm，稳健跨度由 8.602 nm 降至
8.227 nm；随后原力场 EM 的 Fmax 达 22330.869 kJ mol-1 nm-1，并产生 391 个 bond fail、49 个
angle fail 和 55 个 piercing。由此否决在每个致密化小段中无条件重跑全局 LAMMPS soft cleanup；soft
势适合修复初始严重重叠，不适合反复作用于已经在原力场下验收的成熟结构。

第二个分支改为更保守的统一状态机：每段只对 x、y 做 1% 仿射缩放，保持 z=15 nm；先做完整几何
预检，再执行原 LigParGen+RESP 力场 GROMACS EM、20 ps 固定盒 300 K NVT 和第二次原力场 EM，最后检查
bond、angle、piercing、wall、Cl-、原子/拓扑一致性和单一连通性。任何一项失败即停止，不以 soft 势
掩盖。segment 2--24 全部通过；最后一段为接近目标盒长而使用较小的末段缩放。xy 盒长由 6.69428 nm
降至 5.27400 nm，膜原子完整 z 跨度由 9.490 nm 持续扩大到 11.943 nm，稳健 z 跨度由 8.602 nm
扩大到 11.191692 nm，连续占据 47 个 0.25 nm 分箱（11.75 nm），占据区间内部没有空分箱。最终原
力场 EM 的 Fmax 为 485.586 kJ mol-1 nm-1，bond fail=0、angle fail=0、piercing=0、wall violation=0，
且共价网络仍为单一连通分量。该受控分段方法因此能生成瞬时几何完整、z 范围确实扩大的压缩检查点：
`staged_affine_300k_v1/segment_024/post_relax_em.gro`，SHA256 为
`e9e4160f478111d7c6a496c37f5f78620f3e34a78a7d5b5f27a3abf202d8e921`。

但必须用解除强制面积后的物理响应判断其是否能成为正式膜。以该检查点为起点执行 100 ps、300 K、
semiisotropic 100 bar 原力场释放试验，保持 z=15 nm 和双墙，仅允许 xy 自由响应。体系在最初时刻的
横向压力极高（Pxx/Pyy 约 25864/26885 bar），100 ps 内 xy 盒长由 5.27400 nm 自动重新膨胀到
6.51042 nm；膜完整 z 跨度由 11.943 nm 收缩到 9.728 nm，释放后 EM 为 9.724 nm，稳健跨度由
11.191692 nm 降至 8.985923 nm。释放后 EM 仍保持 Fmax=442.19617、bond/angle/piercing 均为 0、墙面
和连通性均通过，说明失败不是局部坏键，而是当前交联拓扑的宏观平衡形态本身倾向于较大 xy 面积和较薄
z 占据。

因此本次实验得到两个明确结论。第一，每段检查 z 范围非常必要：它证明受控 xy 压缩期间膜确实向 z
展开，而不是单纯提高局部密度。第二，压缩结束瞬间的几何通过不是充分验收条件；解除外加面积约束后的
短时原力场稳定性必须成为独立硬门槛。当前 15 nm 压缩检查点未通过该稳定性门槛，不得发布为正式膜，
也不应将这套面积压缩直接整合进生产流程来掩盖 topology-only 长距离成键造成的宏观应力。它可以作为
诊断工具，证明目标厚度在几何上可达到，但稳定解仍需从 selector、动态分批交联或更合理的初始接触网络
上解决。若今后科学模型本来就要求恒定横向面积，可以显式采用固定面积 ensemble，但那是不同的物理
边界条件，必须在协议和审计中清楚声明，不能与 100 bar 自由横向平衡的膜混为一谈。

用户进一步确认上述 100 ps 原力场释放模拟是否使用 100 bar。对实际 MDP 的复核结果为：`dt=0.002 ps`、
`nsteps=50000`，总时长正好为 100 ps；压浴为 C-rescale semiisotropic，`ref-p=100.0 0.0`、
`compressibility=4.5e-5 0.0`。因此 100 bar 只施加于耦合的 xy 平面，z 方向 compressibility 为零、盒高
固定为 15 nm；同时使用 `pbc=xy` 和两面 GROMACS 墙。该试验不是固定 xy 面积模拟，而是有意解除此前
仿射压缩约束，让横向面积在 100 bar 下自由响应，以检验压缩结构能否保持稳定。

用户询问该宏观回弹是否因为膜上部和下部链段被交联剂连接。对 15 nm 正式隔离成品所继承的 selector
输入重新核查后，答案是基本肯定，而且存在直接的交联对证据。该成品来自完整候选图的
`topology_only_experimental` 选择，配置为 `distance_constraint_enforced=false`、`distance_weight=0.0`；
即拓扑配额决定选边，而反应前几何距离既不是硬门槛也不进入代价。120 对中有 63 对端点的反应前 z
间距超过 50 A，中位 z 间距为 51.410 A，最大为 116.850 A。最大跨层边连接 chain 3/序号 32 与
chain 4/序号 46，两个反应端点分别位于 z=146.550 A 和 29.700 A，确实把接近盒上部与接近盒下部的
链段直接纳入同一共价连接。

这不应简单描述为每条“上方整链”都与“下方整链”相连；准确说法是大量被选反应位点分属相隔很远的
z 层。XLK 的实际尺寸不可能桥接 5--12 nm，生成短共价键和后续修复时只能把这些远端链段拉到一起，
从而驱动网络沿 z 塌缩。强制减小 xy 面积时，仿射形变和固定面积暂时迫使网络向 z 展开，但也积累了极高
横向应力；解除面积约束后，100 bar 压浴允许 xy 膨胀，网络便回到较低应力、较薄的 z 形态。因此本次
释放回弹与长距离跨层交联机制高度一致，而不是 100 bar 压浴或局部坏键本身造成的偶发现象。严格的因果
对照仍可通过移除/替换这些长 z-gap 边后重复同一释放实验完成，但当前统计和最大跨层边已经构成很强证据。

用户据此指出这些连接会把膜拉得很扁。该判断与模拟响应一致：远距离跨层端点一旦被强制转换成正常短
共价键，结构修复就会把上下链层向中间拉拢；semiisotropic 压浴同时允许 xy 面积增大以释放横向和共价
网络应力，最终表现为 xy 更宽、z 占据更薄。需要区分的是，跨层交联本身并非都不合理：如果两个不同
z 层的链段由于构象折叠或热运动已经进入 XLK 可达距离，它们的连接有助于形成贯穿厚度的网络。真正需要
禁止的是“只因拓扑配额合适，就把反应瞬间仍相隔数纳米的端点直接成键”。后续 selector 应结合动态接触
和模板可达性分批成键，而不是再次采用零距离权重的完整图一次性建立全部 120 对。

## 2026-10-08：交联度研究目录、可移植化学包与历史 bulk3d 输入核实

用户询问 `Different_Degree_of_Crosslinking` 是否专门用于制膜。文件系统核实表明，该项目目录中的
`091/181/271/361` 及其 `80/100/120/140` 子目录确实是按组分和交联剂数量组织的 dry2d 制膜任务、
Slurm 启动脚本和结果目录；因此从项目用途看，它是二维膜研究目录。但目录中的
`PYRIDINE_*_LIGPARGEN_RESP.cpgpkg` 不应被理解为“二维膜专用力场”。`.cpgpkg` 保存的是化学输入、
单链结构、LigParGen+RESP 参数和可移植 provenance，几何模式由后续 `dry2d-build` 或 `bulk3d-build`
决定。同一合格包可以服务二维膜和三维体相构建，dry2d 的墙原子类型仍应由运行期 wall contract 动态
提供，而不应写进通用化学包。

历史目录也已按实际路径确认：
`system091_crosspargen_dry2d_transfer_20260924`、`system181_crosspargen_dry2d_transfer_20260924`、
`system271_crosspargen_dry2d_transfer_20260924` 和 `system361_crosspargen_dry2d_transfer_20260924`
中分别存在 `PYRIDINE_091/181/271/361_LIGPARGEN_RESP.cpgpkg`。当前
`Different_Degree_of_Crosslinking/091|181|271|361/` 也各保留了一份对应包。因此此前的 bulk3d
工作流确实可以直接使用这些 `.cpgpkg` 作为化学与力场输入；需要依赖新版 CrossParGen 正确忽略包中
历史任务的 `box_nm` 元数据，但无需因 W 墙类型或几何模式另造一份分子力场包。

## 2026-10-08：15 nm 动态可达分批成键实验推进到 60 条交联

为验证“只有已经进入 XLK 实际可达窗口的位点才正式成键”，隔离实验先以严格 10--20 A 端点距离
建立 40 条正式交联，再通过原力场接触重排和受控预接触形成满足最终拓扑配额的候选图。候选端点必须
属于 branch 3--8；实验中曾发现未过滤 branch 1/2 会产生表面上可行但违反正式配额的 stage-110
方案，该路径已经判为无效，未用于后续成键。

在同一套最终 120-link 可行解中抽取了满足阶段配额的 60-link 子集，并从经过预接触的真实坐标一次性
新增 20 条交联。该批次完成 topology、120 个 Cl- 插入、8-rank LAMMPS 局部修复、原 LigParGen+
RESP 力场 GROMACS EM 和最终 counterion 验证，结果为 `accepted=true`；最终 bond fail=0、angle
fail=0、piercing=0，原力场 Fmax 低于 100 kJ mol-1 nm-1。过程中原力场 EM 后曾重新出现局部穿环，
状态机按约定返回 push-ring、局部成键修复和 soft-CG，而不是直接接受或用 soft-NPT 掩盖，随后再次
通过原力场 EM。

本轮也明确了一项必须保持的实现原则：旧坐标中可达的“保留完成方案”不能直接用于下一批。每次正式
松弛后都必须从新的 selector-view 坐标刷新端点位置、重新计算 xy 最小镜像距离和 z 间距，并只允许
当前距离仍在 10--20 A 窗口内的新边进入下一批。60-link 终态虽然局部几何已经验收，但直接按其当前
接触图求最终 120-link 完整硬约束仍不可行，因此下一步是先执行原力场接触重排，再重新求解；若仍缺少
必要链对，只对明确缺失的链对执行受控预接触，不降低最终 120 条交联、每链/branch 配额、pair cap、
pair coverage、伙伴数和端点唯一性硬门槛。

## 2026-10-09：10--20 A 可达窗口的含义及 15 nm 动态分批成键最终验证

用户询问为什么本次距离窗口采用 10--20 A，而不是旧 selector 的 10--50 A。该范围只用于本轮隔离
实验的“新边在正式成键瞬间是否可达”判定，不是声称 10--20 A 是唯一永久参数。XLK 模板两个端点的
理想间距约为 14.70 A；10 A 下限避免把已经过近、容易造成模板折叠或严重重叠的端点直接成键，20 A
上限给模板放置和后续局部松弛保留约正负 5 A 的容差，同时阻止把相隔数纳米或位于膜上下远层的端点
直接转换成短共价键。该窗口只约束每一批新增的边；已经成键的旧边在后续原力场构象松弛后，其端点
几何距离可以超出该窗口，因此计划审计中的全体边最大值不能误读为新边违反可达性。长期实现更适合把
固定窗口升级为基于 XLK 构象库和模板试放置的可达性判据，但在完成该模型前，10--20 A 是有物理含义
的保守实验范围。

隔离实验随后依次完成了 80、100、105、110 和 115 条交联的批次重建。每批均从最新原力场终态刷新
接触图，并经过 topology gate、Cl- 生命周期、8-rank LAMMPS 局部修复和 GROMACS 原力场 EM；各批
最终均为 `accepted=true`。stage115 之后直接补最后 5 条边不可行。诊断证明根因不是缺少任意近邻，
而是中间阶段的贪心选择已经把若干链对用到 `pair_max=5`，剩余链端点的度数序列无法同时满足每链
24 个端点、branch 3--8 各 40 个端点、40 类链对覆盖和每链至少 7 个伙伴。继续拉近距离不能修复这种
组合死端。因此状态机回溯到已经完整验收的 stage80 拓扑锚点，但使用经过后续多轮原力场松弛后的最新
坐标，联合求解最后 40 条边；这属于受约束回溯，不是放宽门槛。

最终计划
`experiments/dynamic_reachable_crosslinking_v1/15.0nm/plans/stage_120_backtracked_from_080_after_precontact2.json`
满足全部硬约束：120 条交联、每链 24 个端点、branch 3--8 各 40 个端点、链图单一连通、40 类链对
覆盖、最小伙伴度 7、单链对最多 5 条。相对 stage80 重新选择的 40 条边在当前坐标中的距离为
13.1198--18.5032 A，全部位于 10--20 A 可达窗口；计划中全体边的 24.6164 A 最大值来自已存在的
stage80 边。最终全原子批次保存在
`experiments/dynamic_reachable_crosslinking_v1/15.0nm/batch_120_replanned_from_080/`。初始模板重建产生
247 个 bond fail 和 2 个 piercing；定向穿环修复、局部键修复和多核 soft 松弛将其清零，随后原
LigParGen+RESP 力场 GROMACS EM、240 个 Cl- 检查和完整 QC 全部通过，批次审计为
`accepted=true`。

最后没有把能量极小点的瞬时通过当作实验结束。以最终 EM 结构执行了 100 ps、300 K、固定盒子、
`pbc=xy`、双墙的原力场 NVT 稳定性测试，实际 `grompp=0`、`mdrun=0`，轨迹后仍为 bond fail=0、
angle fail=0、piercing=0、wall violation=0；缺失 bond/angle 参数均为 0，最大键长参数偏差为
0.1517 A，共价网络保持一个连通分量，120 个 XLK 均保持两个外部连接。非 Cl 原子 z 跨度由
14.461 nm 变为 14.185 nm，15 个 1 nm 分箱在模拟前后均全部有占据；最终最小共价网络墙距为
0.302 nm，最小 Cl- 墙距为 0.829 nm。完整审计位于
`experiments/dynamic_reachable_crosslinking_v1/15.0nm/final_stability_100ps/stability_audit.json`，结果为
`accepted=true`。这证明“当前可达边分批成键、批间原力场重排、必要时定向预接触、组合死端回溯、
最终原力场稳定性验收”能够在 15 nm 体系上形成符合全部拓扑和几何硬门槛的 120-link 网络。

## 2026-10-09：隔离实验成功不等于固定专家系统已经具备同等推理能力

用户指出，本轮动态可达实验的实际推进方式包含“运行既有方案、观察失败证据、由大语言模型追溯根因、
提出新的诊断或回溯策略、再修改实验流程”的开发闭环；把最终步骤直接写成固定程序后，程序本身不会
自动拥有这种开放式归因和方案发明能力。该判断正确，必须明确区分“已经验证一个成功轨迹”和“已经
实现能自主处理所有类似情况的通用生产算法”。

本轮 stage115 就是具体例子：各局部硬门槛均通过，但最后 5 条边的 MILP 不可行。固定程序若只知道
“不可行就继续预接触”，会不断拉近端点而无法解决问题；进一步分析才发现 stage115 已把若干链对用到
`pair_max=5`，剩余度数序列在组合上不可扩展，必须回溯到 stage80 并联合重选后续边。这一推理不是
原状态机自动产生的，而是根据多个诊断结果进行的模型层归因。

合理的生产架构不应假装把开放式科研推理完全写成规则，而应分层处理。底层确定性执行器负责物理硬门槛、
文件 provenance、可重复计算和事务式检查点；中层规划器应加入前瞻可扩展性检查、失败分类、有限状态
恢复和受控回溯，例如每个中间 stage 都必须证明至少存在一个满足最终配额的 completion，而不能只验证
当前 stage 合法；未知或重复失败则以完整诊断包 fail closed。上层可以由研究者或受审计的推理代理读取
诊断包、提出新假设和隔离实验，但它不能在生产运行中静默修改科学门槛或直接宣布通过。这样可以把本轮
已经证明具有普适性的经验固化进算法，同时承认新型失败仍需要研究推理，而不是把 CrossParGen 错误地
包装成无所不能的专家系统。

## 2026-10-09：将 15 nm 动态可达流程扩展到 17.5 和 20.0 nm

用户要求使用与 15 nm 相同的原则制备 17.5 和 20.0 nm、10 条 DP150 链、120 条 XLK 的二维交联膜。
本轮仍坚持“远距离全图只用于规划预接触，正式成键瞬间新增边必须重新读取当前坐标并落在 10--20 A”这一
边界。为避免实验脚本继续隐含 15 nm 假设，`run_staged_batch.py` 改为从每个输入 GRO 的 box line 读取
真实 z 盒高；17.5 和 20.0 nm 因而使用相同执行器而不需要厚度专用分支。受控预接触新增显式端点模式，
将端点位移拆成 x/y/z 三个 `direction-periodic` pull coordinate，并支持 ramp 或在完整 100 ps 内保持
目标分量。实践表明，对最后一批相距数纳米的指定端点，单次 ramp 可能在轨迹结束时只瞬时到达目标，
随后又回弹；以 10,000 kJ mol-1 nm-2 在目标位置 hold 一段后，才可稳定进入正式 10--20 A 窗口。

两个厚度都出现了“当前阶段合法但无法扩展到最终 120 条”的组合死端。新增的
`plan_final_extensible.py` 先在全距离候选图上联合求解剩余边，再检查 stage110/stage115 子集是否还能完成
最终约束；该结果明确标记为 `guide_only` 和 `accepted=false`。预接触后 `materialize` 必须从最新 GRO
刷新端点坐标，同时验证新增边距离和完整阶段拓扑合同，只有此时才可生成正式 accepted plan。17.5 nm
从已验收的 110-link 状态回溯重选 stage115/120；20.0 nm 从 stage105 联合重选最后 15 条，依次完成
110、115 和 120。最终两套都满足：每链 24 个端点、branch 3--8 各 40 个端点、40 类链对覆盖、每链
至少 7 个伙伴、单链对最多 5 条、端点唯一且链图为单一连通分量。

17.5 nm 的最终批次位于
`experiments/dynamic_reachable_crosslinking_v1/17.5nm/batch_120_final/`，原力场 EM 终态为
`package/cleanup_profiles/post_crosslink_product/workdir/final_lbfgs.gro`。随后 100 ps、300 K、固定盒高、
`pbc=xy` 的无偏原力场验证位于 `17.5nm/final_stability_100ps/`，审计为 `accepted=true`；轨迹末端
bond fail=0、angle fail=0、piercing=0、wall violation=0，网络 component_count=1，120 个 XLK 均有
正确外部连接，`grompp` 和 `mdrun` 返回码均为 0。

20.0 nm 的最终 120-link 模板重建先产生大量异常键及 3 个穿环。局部修复将其清零，但前两次原力场
EM 后穿环重新出现，因此严格按统一状态机返回定向去穿环和多核 LAMMPS soft 修复；两轮仍不能得到稳定
终态后，才进入后置 soft-NPT。只执行一个 10,000-step 分段便通过随后原力场 EM 和全部硬 QC，批次路径为
`experiments/dynamic_reachable_crosslinking_v1/20.0nm/batch_120_final/`，原力场终态为
`package/cleanup_profiles/post_crosslink_product/workdir/final_segmented_soft_npt_forcefield_em.gro`。最终
100 ps 无偏验证也为 `accepted=true`，bond fail=0、angle fail=0、piercing=0、wall violation=0、
component_count=1、XLK count=120，`grompp=0`、`mdrun=0`。

这里必须区分“当前硬 QC 接受”和“材料占满名义盒高”。17.5 nm 无偏测试末端的非 counterion z 跨度
约为 15.457 nm；20.0 nm 则从测试前的 19.510 nm 收缩到约 11.926 nm，15 个 z 分箱中有 10 个被占据。
因此 20.0 nm 结果是一个拓扑、几何和短时稳定性均合格且盒高保持 20 nm 的模型，但不能据此宣称材料
持续占满 20 nm。若科研问题把“实际材料厚度接近名义厚度”也作为验收条件，应另行增加 z 占据率或跨度
硬门槛；不能把现有 `accepted=true` 扩大解释为厚度门槛也已通过。

## 2026-10-10：20 nm 结果证明现有 accepted 合同不足以代表目标膜厚

用户根据 20.0 nm 结果指出当前方法仍不合理。该判断成立：当前状态机保证的是 120 条交联、拓扑配额、
单一连通网络、键/角/穿环/墙面检查和短时原力场动力学稳定，但没有把材料 z 方向占据作为硬门槛。
20.0 nm 体系在 100 ps 无偏测试前的非 counterion z 跨度为 19.510 nm，测试后缩至 11.926 nm；占据分箱
由 15/15 降为 10/15。因而 `accepted=true` 只能说明“20 nm 固定盒高中的网络在现有局部硬门槛下可
运行”，不能说明获得了实际厚度约为 20 nm 的膜。

现有流程存在三个结构性缺口。第一，10--20 A 只限制每条新增 XLK 在成键瞬间可达，却不保证最终网络在
z 方向形成均匀、逐层贯通的支撑骨架；全局连通可以由集中在中部的局部边满足。第二，定向预接触能够把
指定端点拉入可达窗口，但也可能把原本分离的 z 层带向中部；当前没有逐批检查厚度保持。第三，固定 z
盒高和双墙只限定边界，不会主动填充真空；当固定链数和质量不足以稳定占据较大体积时，原力场会允许
材料收缩成较薄的致密层。20.0 nm 批次的 xy 盒长还从约 6.1135 nm 增至 6.59434 nm，体积进一步增大，
这会降低平均材料密度并加重形成真空层的倾向。

下一步不应通过继续拉远距离端点或仅延长退火来掩盖该问题。合理修改应包括：把稳健分位数 z 厚度、
z-bin 占据率和最大内部真空间隙加入候选及最终验收；将端点按 z 层分组，要求每个相邻层界面具有足够的
10--20 A 局部桥接，同时保留每链、branch、链对覆盖和伙伴数门槛；每批成键及每次原力场松弛后检查
厚度，出现不可逆收缩时回溯而不是继续累积；限制或取消会显著扩大 xy 面积的 box/relax，改由目标质量
密度决定 xy 面积。还必须承认物理可行性边界：若同样的 10 条 DP150 链和 120 条 XLK 在撤除构建约束后
始终自发收缩，则稳定 20 nm 厚度可能需要增加链数/质量、减小 xy 面积或引入具有物理依据的支撑环境，
而不能仅靠 selector 改写来实现。

## 2026-10-10：20 nm 分层局部可达隔离实验与 10 链可行性边界

用户批准按 z 层划分端点、要求相邻层桥接、逐批检查稳健厚度/分箱占据/最大真空间隙并限制 xy 膨胀的
隔离实验，同时明确在解除约束后仍收缩时应测试减小 xy 或增加链数，而不是继续拉远端点。本轮没有修改
正式 `dry2d-build` 默认流程；实现位于 `experiments/layered_reachable_thickness_v1/`，并复用此前已经
验证的局部修复、8-rank LAMMPS soft 和原力场 GROMACS EM 执行器。

新厚度合同排除 Cl-，使用非 counterion 原子的 0.5%--99.5% z 分位跨度、15 个 z 分箱占据率和内部
连续空分箱数。每个批次还相对原始 4.58945 nm xy 盒长限制最大膨胀为 5%。分层规划将 eligible sites
分为 10 层，约束每层端点数、交联中心数和 9 个相邻层界面的最小桥数；全距离图只能证明未来存在性，
正式 materialization 仍要求新增边在最新坐标中位于 10--20 A。

40、80 和 95 条批次均通过全部几何、拓扑、Cl-、墙面、原力场 EM 和厚度合同。三阶段最终 xy 分别为
4.59822、4.60731 和 4.61790 nm，相对基准仅膨胀 0.19%、0.39% 和 0.62%；稳健 z 厚度分别为
18.71202、18.78461 和 18.94599 nm，15/15 分箱均有占据且最大内部空分箱连续数为 0。95 条结构随后
完成 100 ps、300 K、固定盒高双墙的无偏原力场 NVT；稳健厚度降至 16.64633 nm，即名义盒高的
83.23%，仍为 15/15 分箱且无内部空分箱，所有结构和连通性硬 QC 通过。相比旧 120 条远端预接触方案
最终约 10.55 nm 的稳健厚度，该结果证明分层局部策略显著改善了 20 nm 膜的厚度保持。

实验也给出明确的 10 链可行性边界。95 条前缀若继续满足每链、branch、链对覆盖、伙伴度和端点唯一性
精确约束，下一批至少需要约 28.6 A 的 z 间距；从已验收的 80 条检查点补满 120 条，最小可行上限接近
59.8 A。进一步从原始未交联源重新求解，去掉新增层合同后仍要把 z-gap 上限放宽至约 60 A 才存在
120 条解。因此问题不是某一次阶段贪心或 xy 尺寸，而是 10 条 DP150 链在 20 nm 非周期 z 方向上的
局部端点类型/配额组合不足。缩小 xy 不能消除纯 z 缺口，继续直接拉这些远端点会重现膜向中部塌缩。

按用户约定，下一项科学对照应增加链数。用户进一步指出，增加主链数时不能保持交联剂绝对数量不变，
否则改变了交联比；该纠正成立。10 链/120 XLK 对应每链 12 个 XLK、24 个反应端点，所以 12 链对照必须
使用 144 XLK 和 288 个端点；若六类 branch 继续严格均分，则每类应为 48 个端点，而不是继续使用
10 链体系的 40 个。隔离目录中已成功生成 12 链未交联初始装箱，尚未执行任何交联，因此没有产生错误
交联比的成品。自动几何预检给出的未松弛 xy 为 31.394 nm；该稀疏初态必须先完成普通 first-dry 致密化，
不能直接用于接触图结论。本轮因此不伪造 12 链成功，也不把 95 条结构冒充 120 条成品。当前结论是：
10 链局部方案在 95 条处稳定，但无法在不使用远 z 端点的情况下满足 120 条现有硬拓扑合同；更高链数
对照必须按相同比例同步增加 XLK 后再测试。

## 2026-10-10：当前 dry2d-build 对 20 nm 未交联膜的 120-link 隔离复测

用户要求直接复测当前生产 `dry2d-build` 能否把已有 20.0 nm 未交联膜完成为 10 条 DP150 链、120 条
XLK 的交联体系。为避免覆盖原始厚度敏感性任务，将完整旧 run-dir 复制到被 Git 忽略的
`experiments/layered_reachable_thickness_v1/20.0nm/current_dry2d_build_probe/`。当前续跑规划正确把边界识别为
`selector`，复用了 accepted 的装箱、first-dry 11 ns、post-EM 和 pre-crosslink cleanup；没有重新运行
11 ns。旧的未完成 selector 临时池也先移到隔离目录旁保留，而非删除。

第一次保持 CLI 默认 `selector-distance-policy=window`。当前坐标中共有 900 个 eligible sites，并生成
33,884 条满足旧 10--50 A 窗口的候选边，端点墙过滤没有删除候选。因为边数超过 30,000，selector
直接进入全局二进制 MILP；运行约 20 分钟后仍未产出选择结果或进度审计，故人工终止并保留候选池。
这说明默认路径的当前首要问题不是“20 nm 没有窗口内候选”，而是大窗口候选图的全局 MILP 在进入其他
策略前墙钟成本过高。该中止发生在正式 plan 产生之前，没有生成或接受任何交联结构。

第二次使用同一个当前 `dry2d-build` 的公开选项
`--selector-distance-policy topology-only --execute-topology`。selector 数秒内选满 120 条边和 240 个唯一
端点，same-chain=0、duplicate endpoint=0、链对覆盖 41、最小伙伴度 7，所有现有链/branch/序列/覆盖
硬约束均通过，且 selector 在本次只调用一次。随后全原子 XLK 插入在第一个无法拟合的交联处硬失败，
没有到达 topology gate。所有端点目标候选经固定端点 ETKDG+UFF 后，XLK 最大内部键仍为
4.224--4.582 A，超过生产默认的 4.000 A `repairable pre-cleanup` 上限。

该失败不是力场缺参、未交联膜失败或 11 ns 复用失败。所选 120 对的直接端点距离为
8.6533--165.829 A，中位数 54.652 A；111 对超过 20 A，67 对超过 50 A。纯 z 间距最大 160.28 A，
88 对超过 20 A，55 对超过 50 A。此前成功的动态分批实验并未关闭 4 A 内部键门槛，而是先通过最新
原力场坐标、分批松弛和受控预接触，将每批新增边带入 10--20 A 可达窗口后再正式成键。因此不能把
本次结果解释为“只需放宽 4 A 即可”：那会重新允许不可达远层端点直接成键，并重现 20 nm 膜向中部
塌缩。当前准确结论是：`dry2d-build` 已能为该输入找到拓扑上合格的 120-link 方案，但尚未集成动态
可达分批成键/回溯状态机，所以当前生产入口仍不能安全完成该 20 nm 膜的全原子交联与 topology gate。

## 2026-10-10：全局 MILP 加速隔离测试及 20 nm 阻塞位置勘误

用户要求隔离测试全局 MILP 的加速办法，并提出 xy 尺寸较窄时应允许链与相邻周期镜像发生交联。本轮
只新增 `experiments/window_milp_acceleration_v1/` 基准脚本和记录，所有生成结果写入 `/tmp` 或既有
Git 忽略实验目录，没有修改正式 selector、生产 run-dir、LAMMPS/GROMACS 输入或硬门槛。

首先必须勘误上一节对 20 nm 默认窗口运行的阶段判断。中止目录只有 `candidate_pool_audit.json`，没有
`pinned_v5_initial_xlink_selection_report.csv`；按 `run_selector()` 的调用顺序，33,884 条候选边生成后，
程序仍停留在旧 pinned-v5 启发式初选，尚未返回到 CrossParGen 的 `_refine_topology_uniformity()`，所以
当时并未真正进入全局 MILP。隔离绕过旧初选后，完整 33,884-edge MILP 约 3.35 s 即证明当前 10--50 A
距离窗与全部硬拓扑合同的组合不可行。该案例的主问题是约束/物理可行性，而非 MILP 求解慢。

真正的性能基准选用历史审计中全局 MILP 显著耗时但最终可行的生产数据。361/140 原耗时 633.995 s，
181/140 为 642.620 s，271/80 为 655.992 s，091/80 为 690.841 s。实验保留成熟初选的所有边，并按
“每个端点--伙伴链最近 K 条候选”构造确定性子图；子图无解时逐级扩展，最终仍可回退完整图。任何解都
继续调用原生产 hard-gate validator，因此子图只能减少搜索域，不能产生虚假科学通过。

第二项改动仅用于实验：将边保留/距离偏好目标替换为常数零，把 fallback 恢复为“找到第一组满足全部
硬约束的可行解”。这是本轮最主要的加速来源。361/140 的 K=1 子图为 6,080/45,000 edges，1.33 s
通过；181/140 的 6,921/44,412 edges 用 1.37 s；271/80 的 6,593/44,648 edges 用 7.66 s。
091/80 的 K=1 在 30 s 内未找到解，自动扩至 K=2 后以 13,392/45,000 edges 在 17.34 s 通过，含失败
层的逐级总耗时为 48.43 s。因此不能固定 K=1，正式方案应从 K=2 起按 K=4、8、完整图确定性扩展。

361/140 的加速解包含 140 条边、零重复端点、全局和每链 branch 违例均为零、最小序列间隔 3、最大
未交联区段 9、链对覆盖 43、最小伙伴度 8。两次独立复跑得到相同 selected-edge SHA256
`8fcf7bf6c2be421be019527c036f7d43344ea65fe7a17299ab542caba5fd67c9`。即使不稀疏候选图，完整
45,000-edge 常数目标 MILP 也只需 3.83 s，证明取消非必要目标优化是首要收益，子图缩减是第二层收益。
精确保留旧 chain-pair counts 应仅给予很短的内部偏好预算；后续全局重排仍严格约束交联数、端点唯一、
每链配额、pair count 上限、pair coverage、伙伴度、branch 配额、序列间隔和最大未交联区段。

周期镜像方面，当前 `pinned_v5_selector.py` 已在 xy 方向使用 minimum-image convention，并在 pdb2gmx 前
重映像交联端点。361/140 的 45,000 条候选中有 13,771 条（30.6%）跨 xy 周期边界，最终 140 条边中
有 32 条跨边界，说明“不同链连接到相邻周期镜像”已经生效。候选生成刻意只枚举不同 chain，未允许
同一链与自身镜像成键。若将来科学上需要周期自连接，必须把边记录为带晶格平移标签的周期图，并验证
非零 winding rank；普通 self-loop 不能冒充连接了另一条主链，也不能用于满足有限胞内单一连通分量。

为遵守用户强调的简洁性，又对历史最慢之一的 091/80 直接运行完整 45,000-edge 常数目标 MILP。它仅用
2.36 s 即找到合格解，branch 全局/每链违例均为零、最大未交联区段 12、链对覆盖 40、最小伙伴度 7；
相比之下，先尝试不可行的 K=1 再扩至 K=2 共耗 48.43 s。因此最终生产建议进一步简化：当前规模直接
使用完整候选图的 feasibility MILP，不默认引入候选稀疏状态机；也不继续优化精确保留旧 pair counts
这一非硬门槛偏好。候选缩减只作为未来远大于 45,000 edges 时的内部后备，而且不增加用户模式选项。

## 2026-10-10: 20 nm adaptive endpoint-distance-window isolation

The user requested a 20 nm system181 isolation test that retains the lower
endpoint-distance limit at 10 A, starts with the production 50 A upper limit,
and increases only that upper limit by 5 A whenever the selector cannot satisfy
all hard gates. We agreed that selector feasibility alone is insufficient: the
first feasible 120-link plan must continue through all-atom linker placement,
the current geometry-repair state machine, original-force-field GROMACS EM,
formal annealing, and thickness/uniformity QC. The experiment is deliberately
kept outside production defaults and does not permit the topology-only fallback.
Before inspecting the final result, the thickness interpretation was fixed at a
strong robust-z-span target of 17.0 nm (85% of the 20 nm box), a minimum
reasonable span of 16.0 nm (80%), at least 14/15 occupied z bins, and no more
than one consecutive empty interior bin, in addition to all existing chemical,
topological, wall, connectivity, geometry, and original-force-field EM gates.

隔离扫描结果显示，10--50、10--55 和 10--60 A 窗口在全部现有拓扑硬约束下均为 MILP 不可行；
10--65 A 是首个可行窗口，共有 38,522 条候选边，1.747 s 内得到 120 条边和 240 个唯一端点。
最终方案的链对覆盖为 40、最小伙伴度为 7、单链对最多 5 条，所有 branch、序列间隔和最大未交联
区段门槛均通过。所选距离为 10.423--64.886 A，其中 12 条超过 50 A。该方案随后完成全原子构建、
常规局部修复和原力场 EM；两轮仍未完全通过后进入既有分段 soft-NPT，第一段 10,000 steps 即通过，
之后的原力场 EM、bond、angle、piercing、wall 和单一连通网络门槛均通过。

100 bar 正式退火运行到完整的 7379.2 ps checkpoint 时，用户根据中间表现要求优雅停止并从同一坐标、
速度和盒子建立 200 bar 隔离分支。该点非 Cl 原子的 0.5%--99.5% z 跨度为 17.184 nm、15/15 分箱
有占据，xy 面积为 25.753 nm2。200 bar 分支保留原温度程序的剩余部分、双墙、`pbc=xy`、
semiisotropic 和 z 压缩率为零，只把 xy 参考压强从 100 改为 200 bar；从 7379.2 ps 继续到总时间
11 ns 后执行原力场 post-EM，Fmax 为 451.511 kJ/mol/nm。

200 bar 确实把 xy 面积压到 22.158 nm2，但 post-EM 后稳健 z 跨度反而降至 15.645 nm，只有
14/15 分箱有占据。轨迹表明前约 500 ps 内跨度已降至约 15.67 nm，之后在高温保温和降温阶段始终
维持约 15.6 nm。最终 bond fail=0、angle fail=0、piercing=0、缺参=0、planarity hard fail=0、
共价网络分量=1、墙面违规=0，全部严格拓扑和空间均匀性检查也通过；但是它低于事先固定的 16.0 nm
最小合理厚度，因此实验总判定为失败。结论是提高 xy 压强能够压缩面内面积，却不会自动迫使网络填满
z，反而伴随 z 收缩；目前不能据此修改生产 selector 距离窗或生产压强默认值。完整数据和审计位于
`experiments/layered_reachable_thickness_v1/20.0nm/adaptive_distance_window_v1/`，200 bar 轨迹为
`pressure_200bar_from_7379p2ps/formal_annealing_200bar.xtc`。

## 2026-10-11：盒高、主链数和交联剂数同比例增长的 dry2d 设计

用户提出新的 system181 二维膜系列：盒高依次为 6、9、12、15、18、21 和 24 nm，主链数分别与盒高
数值相同，DP 保持 150，每套交联剂数保持为主链数的 12 倍。因此七套参数为 `(6, 6, 72)`、
`(9, 9, 108)`、`(12, 12, 144)`、`(15, 15, 180)`、`(18, 18, 216)`、`(21, 21, 252)` 和
`(24, 24, 288)`，元组依次表示盒高 nm、链数和 XLK 数。该设计维持每条主链 12 个双官能交联剂，
避免此前增加链数却固定交联剂绝对数量而改变交联比的问题。

执行方案继续使用同一 `PYRIDINE_181_LIGPARGEN_RESP.cpgpkg` 和正式 `crosspargen dry2d-build` 入口。
命令不显式传入 xy 盒长，让 CrossParGen 按每套当前链原子数、目标装箱密度和 z 盒高重新计算 xy；不
继承化学包内历史 `box_nm`。每套使用独立 run-dir 和 system label，DP150、候选数 1、8 个 GROMACS
OpenMP 线程、8 个 CPU LAMMPS ranks、完整 topology/cleanup/formal annealing 和 energy-saturation
阶段。默认 selector 先使用 10--50 A 窗口，若拓扑硬约束不可行则由当前生产实现自动进入完整跨链图；
所有化学、拓扑、几何、墙面和原力场 EM 硬门槛保持不变，空间均匀性继续完整记录为 report-only。

## 2026-10-11：本机 nohup 顺序提交方案

用户决定不再通过 Slurm 提交上述七套 system181 链数/盒高同比例系列，而是在本机使用 `nohup`。为避免
七个后台进程争用同一块 GPU 和 CPU，新增 `scripts/run_system181_chain_scaled_dry2d_nohup.sh`，整批仅
启动一个后台 worker，并按 6、9、12、15、18、21、24 nm 顺序执行。脚本固定使用经 SHA256 校验的
`PYRIDINE_181_LIGPARGEN_RESP.cpgpkg`、`xpoly-gpu` 环境、8 个 GROMACS OpenMP 线程和 8 个
LAMMPS CPU MPI ranks；每套仍由正式 `dry2d-build` 完成 topology、cleanup、formal annealing 和
energy-saturation 阶段，不增加新的 CrossParGen 模式或服务器架构选项。

每套体系使用独立的持久 run-dir 和追加式控制台日志。批次使用 `flock` 防止重复启动，记录 PID、Git
commit、包哈希、环境和批次状态；任一体系发生硬失败时整批立即停止，不会掩盖错误并继续消耗后续
资源。再次用同一条 `nohup` 命令启动时，已存在的 run-dir 由 CrossParGen 原有审计和 checkpoint
自动判定复用/续跑边界，不需要用户指定 `--skip-*` 或 `--resume-from`。

### 2026-10-11 运行状态检查

本机 nohup 批次于 00:18 启动。6.0 nm、6 chains、72 XLK 体系在 03:20 完成，
`dry2d_completion_audit.json`、正式退火和最终 QC 均 accepted=true；最终原力场 EM 的
Fmax=98.184967 kJ mol^-1 nm^-1，bond fail、angle fail 和 piercing 均为零，selector 只调用一次。

随后批次进入 9.0 nm、9 chains、108 XLK 体系。其装箱、first-dry、交联选择、交联后 cleanup 和
正式退火前 QC 均已完成；pre/post-crosslink cleanup 的 bond fail、angle fail 和 piercing 均为零。
检查时正在运行正式 11 ns GROMACS 退火：前三段均 advanced=true、returncode=0，累计到 941.2 ps；
第 4 段日志在 12 秒观察窗内持续增长，瞬时记录已到约 1065 ps，因此任务仍在正常推进而非停滞。
当前日志未发现 traceback、RuntimeError、GROMACS fatal error、Lost atoms、NaN 或 MPI abort。

第二次检查时，6.0 nm 体系仍保持完整通过。9.0 nm 体系的正式退火已用 37 个成功分段达到完整
11000 ps，`formal_annealing_audit.json` 和 `post_annealing_dry_qc.json` 均 accepted=true；随后进入
能量饱和搜索。第 3 周期结束时能量为 -481691.69 kJ/mol，当前最佳值为 -483129.94 kJ/mol，连续
无显著改善次数为 1/2。检查时正在第 4 周期的降温阶段，最新分段日志在 10 秒内由 78,570 bytes
增长到 95,445 bytes，模拟时间约 946 ps，证明任务持续运行。12--24 nm 的后续体系尚未启动，主日志
中仍未发现 traceback、RuntimeError、fatal error、Lost atoms、NaN、segmentation fault 或 MPI abort。

第三次检查时，6、9、12 和 15 nm 四套体系均已完整结束，completion、formal annealing 和 final QC
全部 accepted=true；其最终 Fmax 分别为 98.184967、75.962273、75.103142 和 84.830170
kJ mol^-1 nm^-1，四套的 bond fail、angle fail 和 piercing 均为零。批次已进入 18 nm、18 chains、
216 XLK；初始 18 链装箱完成，初始局部结构修复后的 bond fail=0、piercing=0，正在执行未交联膜
first-dry 11 ns 退火。40 个分段均 advanced=true、returncode=0，checkpoint 已到 8006.2 ps；第 41
段日志在 10 秒内由 33,672 bytes 增至 47,172 bytes，实时步数约 8,046,000。21 和 24 nm 尚未启动，
批次主日志仍没有任何匹配的硬错误。

第四次检查跨至 2026-10-12。6、9、12、15 nm 仍全部通过，18 nm 已完成 11 ns first-dry、selector
和交联后 cleanup。该体系的 selector 只调用一次并 accepted=true；交联后常规局部修复与两轮原力场
EM 后仍需恢复，因此状态机进入一轮 10,000-step 分段 soft-NPT。该轮 MPI affinity 审计成功，随后
原力场 EM 和全部硬门槛通过，soft-NPT recovery 的 accepted=true、stop_reason 为
`original_forcefield_em_and_all_hard_gates_passed`。post-crosslink final QC 的 bond fail、angle fail、
piercing 均为零，Fmax=475.04675 kJ mol^-1 nm^-1；整体 cleanup 和 pre-EM checkpoint 均通过。

18 nm 随后进入正式 11 ns 退火。前三段均 advanced=true、returncode=0，审计 checkpoint 为
477.9 ps；正在执行的第 4 段实时日志已到约 629 ps，并在 10 秒内由 116,752 bytes 增长至
126,877 bytes。21 和 24 nm 尚未启动，批次仍无硬错误。

### 已完成膜的实际厚度与名义盒高

对已完成的 6、9、12、15 nm 四套体系，使用正式退火后的
`formal_post_em_xy_wrapped.gro`，排除游离 Cl 后重新统计 z 分布。这里明确区分三种口径：全部非 Cl
原子的 min--max 包络、0.5%--99.5% 稳健跨度（99% 主体）和 5%--95% 稳健跨度（90% 主体）。
完整包络分别为 5.500、8.491、11.450、14.413 nm，即盒高的 91.67%、94.34%、95.42%、96.09%；
99% 主体跨度分别为 5.158、7.980、10.808、13.621 nm，即 85.97%、88.66%、90.06%、90.81%；
90% 主体跨度分别为 4.392、7.035、9.608、12.205 nm，即 73.20%、78.17%、80.07%、81.37%。

四套结构在 20 个等宽 z 分箱中均为 20/20 有占据，故不存在宏观连续真空层。90% 主体的上下余量
分别为 0.830/0.778、0.968/0.997、1.202/1.191、1.423/1.372 nm；主体中心相对盒中心的偏移绝对值
均不超过 0.026 nm，说明膜居中非常好。uniformity QC 的局部 5x5 网格稳健厚度范围依次为
3.769--4.727、6.392--7.448、8.843--10.111、11.581--12.651 nm，厚度 CV 依次为 3.56%、3.00%、
2.51%、1.60%，表明较高体系的相对厚度均匀性反而更好。结论是链数与盒高同比例增长确实产生了
随名义高度近似线性增厚、无宏观真空且高度居中的膜；但论文分析应把实测稳健 z 跨度作为膜厚，不能
把 `box_z` 直接当成物理膜厚。

### 2026-10-12 18 nm 完成状态复核

18 nm 体系尚未完成整套 dry2d 工作流。检查时正式 11 ns 退火已有 60 个审计完成分段，全部
advanced=true、returncode=0，checkpoint 时间为 9515.8 ps；正在运行的第 61 段日志在 10 秒内由
65,840 bytes 增至 77,378 bytes，实时步数约 9,599,000，即约 9599 ps。此时尚无
`formal_annealing_audit.json`、`post_annealing_dry_qc.json`、energy-search 总审计、
`dry2d_completion_audit.json` 或外层 `completed.txt`。因此准确状态是正式退火约完成 87% 且正常运行，
不能提前列入已完成膜厚统计；后续还需退火后 QC 和能量饱和搜索。

下一次检查时，18 nm 的正式退火已用 70 个成功分段达到完整 11000 ps，
`formal_annealing_audit.json` 与 `post_annealing_dry_qc.json` 均 accepted=true。任务进入能量饱和搜索：
第 3 周期结束能量为 -971826.75 kJ/mol，当前记录的最佳值约 -971783 kJ/mol，连续无显著改善次数
达到 1/2；第 4 周期已完成升温和高温保持，降温阶段最后一段正常打印 `Finished mdrun on rank 0`。
此时仍未生成 energy-search 总审计、`dry2d_completion_audit.json` 或外层 `completed.txt`，所以科学上的
正式退火已经通过，但整套任务尚需完成第 4 周期 300 K 保持、能量评估和最终验收。21、24 nm 尚未
开始，日志无硬错误。

后续检查显示 18 nm 的第 4 个能量搜索周期完整结束，quenched energy 降至 -973077.56 kJ/mol，成为
新的最佳值并被判定为 significant improvement，因此 no-improvement streak 从 1/2 重置为 0/2；这是
程序继续第 5 周期而未立刻结束的正确原因。第 5 周期 2000 ps 升温已完成，检查时正在 1500 K 高温
保持阶段，实时约 136/1000 ps；当前日志在 10 秒内由 98,280 bytes 增至 107,775 bytes。18 nm 的
formal annealing 和 post-annealing QC 仍保持 accepted=true，但 energy search 和最终 completion 尚未
完成。21、24 nm 尚未启动，整个批次无硬错误。

再次检查时，18 nm 的第 5 周期以 -973455.31 kJ/mol 再次刷新最佳能量，属于显著改善并再次将
no-improvement streak 重置为 0/2。第 6 周期 quenched energy 为 -968202.12 kJ/mol，没有改善，
streak 达到 1/2。任务随后进入第 7 周期；检查时升温日志实时到约 1500/2000 ps，且 10 秒内由
104,188 bytes 增至 114,313 bytes。若第 7 周期也无显著改善，patience 将达到 2/2 并正常停止；若
再次改善，则继续但最多到第 10 周期。18 nm 尚无最终 completion，21、24 nm 尚未启动，日志仍无
硬错误。

下一次检查时，18 nm 的第 7 周期 quenched energy 为 -972472.56 kJ/mol，没有刷新第 5 周期的
-973455.31 kJ/mol 最佳值，因此 no-improvement streak 达到 2/2 并正常结束能量搜索。外层
`completed.txt` 与 `dry2d_completion_audit.json` 已生成，completion accepted=true、crosslinks=216；
最终 QC accepted=true，bond fail、angle fail、piercing 均为零，Fmax=90.634666
kJ mol^-1 nm^-1。18 nm 至此成为第 5 套完整完成体系。

批次随后自动进入 21 nm、21 chains、252 XLK。21 链初始装箱完成，初始 soft cleanup 后 bond fail=0、
piercing=0，正在执行 first-dry 11 ns 退火。24 个审计完成分段均 advanced=true、returncode=0，
checkpoint 到 4147.1 ps；第 25 段实时日志约 4192 ps，并在 10 秒内由 40,780 bytes 增至 51,580
bytes。24 nm 尚未启动，批次无硬错误。

### 2026-10-12 21 nm 交联后修复状态

本次检查确认批次已有 5/7 套体系完整完成：6、9、12、15 和 18 nm 的
`dry2d_completion_audit.json` 均为 accepted=true。21 nm 已用 65 个成功分段完成 first-dry 11 ns
退火并达到 11000 ps，交联前 cleanup 通过；selector 随后得到完整的 252/252 对交联，使用 80 次
trial 后满足 hard quota。交联后初始结构 QC 检出 bond fail=44、angle fail=1037 和 piercing=188，
因此状态机正确进入第 0 轮定向穿环与局部结构修复，而没有把未修复结构送入正式退火。

检查时主进程仍存活，`experimental_push_pierced_rings_outward.py` 已启动 8 个工作进程；8 个子进程
均处于运行态并各自使用约 100% CPU。该脚本在一轮结束后才集中写出 GRO、JSON 和 stdout，所以
15 秒内日志与零字节 stdout 未变化并非停滞证据。当前没有 traceback、RuntimeError、fatal error、
Lost atoms、NaN、segmentation fault 或 MPI abort。24 nm 尚未启动，将在 21 nm 完整结束后由串行
批处理脚本自动开始。

后续检查时，21 nm 的交联后修复已取得明确进展。初始的 bond fail=44、angle fail=1037、
piercing=188 经 box-relax、soft LAMMPS、guided bond recovery 和 angle restart 后降至 bond fail=0、
angle fail=0、piercing=0；最终 bond 最大绝对偏差为 0.178742 A。生成的
`cleanup_pre_em_box_restored.gro` 通过当前版本 fresh pre-EM 全套复核，
`pre_em_geometry_repair_audit.json` 为 accepted=true、status=valid、source=current_cleanup_execution，
盒高仍为 21.0 nm。

任务随后已进入原力场 GROMACS L-BFGS，使用 1 thread-MPI rank、8 OpenMP threads，并启用
`-nb gpu -pme cpu -bonded cpu -gpu_id 0`。主 batch 和 CrossParGen 进程均存活，日志及审计中仍无
硬错误。当前完整完成数仍为 5/7；21 nm 尚需通过本轮 GROMACS EM、最终 QC、正式 11 ns 退火和
能量饱和搜索，24 nm 尚未启动。

### 2026-10-12 人工中止 chain-scaled 批次

按用户要求，向该批次的独立进程组 PGID 66411 发送 SIGTERM。等待 8 秒后进程组为空，并再次确认
没有残留 CrossParGen、GROMACS、LAMMPS、21 nm 或 24 nm 子进程；24 nm 在中止前始终没有启动。
本次只停止运行，没有删除或改写既有完成结果。

21 nm 的中止边界可明确追溯：iteration 000 已事务式写入 `completed_audit.json` 和
`latest_valid_checkpoint.json`，`pre_em_geometry_repair_audit.json` 仍为 accepted=true。随后原力场
GROMACS L-BFGS 已正常结束，日志记录 Fmax=83.742203 kJ mol^-1 nm^-1 且 `Finished mdrun on rank 0`；
但该 EM 输出的 fresh QC 检出 bond fail=7、angle fail=0、piercing=1，因此程序正确进入
`cleanup_em_retry1_r1_pushring` 局部修复。SIGTERM 到达时正运行这一 post-EM 修复子步骤，其输出尚未
形成 completed checkpoint。以后恢复时应从已验证 checkpoint 和未完成的 post-EM 修复边界继续，
不应丢弃 6--18 nm 的五套完整结果或 21 nm 已完成的前置阶段。

### 2026-10-13 chain-scaled 批次重启方法

用户询问如何重启人工中止的批次。核查确认 `batch_status.txt` 保存了
`state=failed_or_interrupted`、`exit_code=143`；旧 `.chain_scaled_dry2d.lock` 只是 flock 的锁文件载体，
进程退出后锁已自动释放，无需删除。推荐从仓库根目录再次以 nohup 启动同一个
`scripts/run_system181_chain_scaled_dry2d_nohup.sh`，并把 launcher 输出追加到原
`chain_scaled_series.nohup.out`。脚本会覆盖 stale `batch.pid` 和状态文件。

虽然脚本仍按 6、9、12、15、18、21、24 nm 顺序调用，但 `dry2d-build` 在
`dry2d_completion_audit.json` 与当前请求一致且 terminal selection 已完成时会直接打印并复用 completed
candidate。故 6--18 nm 不会重算昂贵阶段；21 nm 将由自动 resume planner 从已有 checkpoint 恢复，
完成后再启动尚未生成 run-dir 的 24 nm。正常重启不应删除任何 lock、audit、checkpoint、GRO 或日志。

### 2026-10-13 chain-scaled 批次重启验证

用户按上述 nohup 命令重启成功。新 batch PID 为 1156614，`batch_status.txt` 为 state=running；化学包
验证 accepted=true。6、9、12、15 和 18 nm 均明确打印 `reusing completed candidate` 并在约 8 秒内
逐套 PASS，证明这五套 completed 结果只做了快速复用，没有重跑 LAMMPS、正式 GROMACS 退火或
能量搜索。尤其 15 和 18 nm 均已完整制膜，重启不代表重新制膜。

批次随后在 01:12:55 进入 21 nm。新生成的 resume plan accepted=true，恢复边界为
`pre_em_geometry_repair`：uncrosslinked packing、pre-anneal cleanup、first-dry EM、first-dry 11 ns、
first-dry post-EM、pre-crosslink cleanup、selector、全原子交联构建和 pdb2gmx topology gate 均为
valid/reuse；counterion 为 migrated_valid/migrate_then_reuse，post-crosslink LAMMPS 由下游 checkpoint
验证，pre-EM repair 为 resumable/resume_next_iteration。后续仅需继续未完成的 final GROMACS EM/QC、
formal annealing、post-annealing QC 和 adaptive energy search，之后才会进入 24 nm。

### 2026-10-13 chain-scaled 恢复失败复核

进一步实时检查纠正了“仍在正常运行”的判断：新 batch PID 1156614 已在 01:17:07 退出，
`batch_status.txt` 为 state=failed_or_interrupted、exit_code=1。6--18 nm 的五套 completed candidate
确实均被快速复用；失败发生在 21 nm 已接受 resume plan 之后，24 nm 因串行批处理在 21 nm 处停止而
没有启动。

精确异常为 `_legacy_cleanup_topology()` 抛出 `FileExistsError: Stale topology backup blocks cleanup`，
残留文件是 post-crosslink workdir 中的 `.topol_gromacs_original.top`。该文件来自上次人工 SIGTERM
中止时尚未退出的 topology 临时切换上下文；当前代码选择 fail closed，未覆盖该备份。因而这是
cleanup topology 临时文件生命周期和断点恢复幂等性缺陷，不是膜化学、交联拓扑、LAMMPS 或
GROMACS 数值失败。修复前不应反复提交同一脚本，也不应未经 provenance 核实就手工删除或覆盖备份。

### 2026-10-13 interrupted topology swap 自动恢复

为使用户能够直接重复完整命令续跑，`_legacy_cleanup_topology()` 现在只对两种可证明属于自身中断的
状态执行恢复：一是 `.topol_gromacs_original.top` 存在且 `topol.top` 恰好是指向
`topol_qc_expanded.top` 的符号链接；二是备份存在而 `topol.top` 缺失，对应 rename 后、建立链接前或
finally 恢复过程中的中断。代码会先把备份恢复为生产 `topol.top`，再正常进入新的临时 topology
上下文，并在退出时恢复生产 topology。

若 backup 与一个普通生产 `topol.top` 同时存在，或当前链接并非 CrossParGen 创建的精确 expanded
target，状态仍被视为歧义并硬失败，不覆盖任何文件。新增测试覆盖正常临时切换、链接中断恢复、缺失
production 恢复和歧义拒绝；`tests/test_cleanup_engine.py` 与 `tests/test_dry2d_resume_plan.py` 合计
30 passed，compileall 与 `git diff --check` 通过。当前环境是 editable installation，因此本机重启前
不需要重新 pip install，也不需要手工删除、移动或改名 topology 文件。

### 2026-10-13 topology 恢复修复后的实时验证

修复后新批次 PID 1165145，`batch_status.txt` 为 state=running。6--18 nm 已完成体系继续按 terminal
completion 快速复用；21 nm 在 01:54:32 开始新 attempt，已越过此前立即触发的 stale backup
`FileExistsError`。检查时 CrossParGen 正从 `resumed_geometry_checkpoint.gro` 对 3150 个环执行 fresh
pre-EM piercing QC，8 个 worker 均处于运行态并各自使用约 99% CPU，证明任务实际计算而非仅状态文件
残留。

活跃上下文中 `topol.top -> topol_qc_expanded.top` 与 `.topol_gromacs_original.top` 同时存在是临时交换
的预期状态；当前修复已先识别并恢复上次中断状态，再重新进入该上下文，正常退出时会把生产 topology
恢复到 `topol.top`。最新文件持续更新至 01:57:31，当前 attempt 没有新的 traceback、RuntimeError、
Lost atoms、NaN 或 MPI abort；24 nm 仍等待 21 nm 完成后启动。

### 2026-10-13 xpoly 交联体系 landscape 与完整交接材料复核

按用户要求阅读了同级目录中的 `xpoly_crosslink_landscape_data.json`、
`xpoly_clear_CRU_crosslink_landscape_audit.xlsx` 和 `xpoly_codex_full_handoff_2026-10-13.md`。JSON 包含
96 条、每条 30 字段的主记录，以及 10 批检索审计、9 条排除/未解决记录和 15 个候选展示体系；ID
完整且唯一，类别为 A=55、B=18、C=16、D=4、E=3，适用等级为 current=33、modest=40、
new-force-field=4、future-template=16、outside-scope=3。Excel 的 Master_Table、Search_Audit、
Excluded_Unresolved 和 Benchmark_Ladder 与 JSON 逐单元格比较均为零差异。Counts 中 application、
backbone 和 reaction 合计 89 是明确标注的 A+B+C 统计口径，并非遗漏 D/E。Markdown 中 96 个 ID
均有独立的 30 字段详细段落，没有缺项。

后续工作继承该交接的边界：这 96 条是候选/审计快照，不是 96 个已经从原文和 SI 独立完整验证的
结构；64 条 reference title、4 条 DOI 仍含 `not_resolved`，多项化学结构为
`inferred_from_source`，因此不能把 55/73 等计数写成完全验证的化学事实。xpoly 的既定定位仍是把
OPLS-AA、RESP、GROMACS residue/topology、网络构建和 QC 组织为可复现工作流，不虚构相对
HTPolyNet 的 fundamental gap，也不把 head-to-head benchmark 设为论文必做项。候选 benchmark
ladder 只作为研究题材和覆盖清单；论文 Results 只能使用 CrossParGen/xpoly 实际完成且可复现的结果。

### 2026-10-13 landscape 检索的双重目的与证据边界

用户补充了当时用于 ChatGPT 联网检索的完整提示词，并明确检索有两个相互关联但不能混淆的目的：
第一，判断开发原 xpoly、现 CrossParGen 是否有足够广泛的实际应用需求；第二，建立 CrossParGen
潜在可构建的交联高分子体系清单，并从中选择值得实施验证的代表体系。提示词为此规定了 A--E 分类、
20 项以上的逐体系字段、跨十类应用领域的分批检索、连续两批新增少于 5 条的停止条件，以及 DOI、
正文/SI、结构图和反应式层面的证据要求。

现有 96 条结果可支持“应用空间广泛、继续开发有实际价值”的保守判断，也可作为测试候选池；其中
A=55、A+B=73、current mode directly suitable=33、current+modest=73。但这些数量不能单独证明软件
方法学 novelty，也不能把候选体系直接当作已经可运行的 CrossParGen 输入。特别是当前输出仍有
64 条 title 和 4 条 DOI 为 `not_resolved`，search audit 只是 summary-level，未保存所有原始 result ID、
查询时间、PDF/SI 页面和 DOI 解析日志，因此尚未完全满足原提示词要求的逐项证据核验。任何体系进入
正式 benchmark 前，仍须核对原文/SI，冻结 CRU/CU、反应位点、产物状态、离去原子、净电荷/
counterion 与参数化需求，再判断是 current mode、modest extension 还是需要新 backend/template。

### 2026-10-13 landscape 二轮证据核验提示词策略

用户决定继续要求 ChatGPT 将现有 landscape 补充到原提示词规定的证据标准。建议不再要求一次性“重新
总结96条”，而是把任务定义为对现有 JSON/XLSX/Markdown 的逐条 evidence remediation：每批只处理
8--12 条，必须实际打开 DOI 落地页、期刊正文和可得 SI，记录证据层级、精确页码/图号/表号/段落、
访问状态与不能核实的字段；不得以 DOI 存在、搜索摘要或综述转述冒充原始证据。

每批应输出 verified records、field-level evidence matrix、change log、unresolved queue 和 updated counts，
且只允许在有新证据时修改原值。`verified` 仅用于已查看原始来源并能定位证据的字段；只能访问摘要、
综述或二手来源时分别标记，无法访问或化学产物不唯一时保留 `not_resolved`。CrossParGen
compatibility 必须与文献事实分开评估：先冻结 chemistry contract，再依据当前代码和文档判断
current/modest/new-backend/future-template。二轮工作优先核验 A 类和推荐 benchmark，完成一批后保存
机器可读 JSON/CSV 及可继续的 checkpoint，再进入下一批。

### 2026-10-13 landscape v2 第一批产物与继续核验判断

复核了新生成的 checkpoint、verified JSON、evidence matrix、unresolved queue 和 change log。五份产物
相互一致，明确只完成 batch 1：审阅 A01、A03、A12、A25、A31、A32、A42、A44、A47、A49
共 10 条，逐字段矩阵为 200 行、change log 为 47 条、unresolved queue 为 75 条；原始 96 条中仍有
86 条未审阅。当前 10/10 仅由出版社或索引摘要支持 polymer--crosslinker pair，完整逐原子 chemistry
contract 为 0/10，CrossParGen 代码适用性验证也为 0。状态总计以 inferred/not_resolved/abstract-only
为主，只有 A32 的独立相关论文提供了 5 个 primary-scheme 字段证据。

因此必须继续发送后续批次提示词，且不是只需再问一次。checkpoint 指定 batch 2 为 A55、B16、B17、
C10、C12、A02、A04、A05、A06、A07；按每批约 10 条还需约 9 批才能完成 96 条的 breadth review。
即便全部 breadth review 完成，付费墙或缺失 SI 导致的高优先级 unresolved chemistry 仍需用户提供合法
取得的论文正文/SI 后再做 depth remediation；不能因重复联网检索而把无法访问的原文自动升级为
verified。每批都应读取并原位更新这五份 v2 文件、递增 checkpoint，保留旧值和变更日志。

### 2026-10-13 landscape v2 第二批产物复核

第二批已按 checkpoint 追加 A55、B16、B17、C10、C12、A02、A04、A05、A06、A07，累计 reviewed
20、pending 76；field evidence 400 条、change log 119 条、unresolved 172 条，结构化 JSON 中三类数组
均无完全重复行，每个 reviewed ID 恰有 20 个字段。新增字段证据包含 37 项 primary text 和 5 项
primary scheme，但本批逐原子 chemistry contract 仍为 0/10，CrossParGen 代码适用性仍未验证。
checkpoint 指定第三批为 A08、A09、A10、A11、A13、A14、A15、A16、A17、A18；C12 的 C→B
仅为等待 ACS Methods/SI 的临时建议，旧分类计数仍被冻结。

发现三个生成物一致性瑕疵，下一批开始前应由生成方事务式修正而不改变结构化证据：verified JSON 根部
`schema_version` 和 description 仍写 batch 1/first 10；Excel sheet 名 `Evidence_200`、`Reviewed_10`、
`ChangeLog_47` 已与实际 400/20/119 行不符；Markdown changelog 的完整 Batch 2 区块被逐字符原样
重复一次（每段 40,202 字符）。这些是表现层/元数据问题，JSON 证据数组、队列和 ID 本身没有重复，
不应因此重做 batch 1 或 batch 2。

### 2026-10-13 landscape v2 第三批产物复核

第三批新增 A08、A09、A10、A11、A13、A14、A15、A16、A17、A18，累计 reviewed=30、
pending=66、evidence cells=600、change log=210、unresolved=291。全部 30 个 ID 唯一且各有 20 个字段；
evidence/change/unresolved/verified/source 数组均无完全重复项。JSON 根 metadata 已更新为 batch 3；Excel
工作表已改成稳定名称 `Evidence_Matrix`、`Reviewed_Records`、`Change_Log`，相应数据行为
600/30/210，queue 和 chemistry contract 为 291/30；Markdown 中重复的 Batch 2 已去除，Batch 2、
Batch 3 与 Batch 4 checkpoint 均只出现一次。

第三批仍无完整逐原子 chemistry contract，也未验证 CrossParGen 当前代码适用性。新增的重要证据边界
包括：A14 原文显示其为 PEGDA 预交联 SAP 的 DEGDGE 表面改性，严格 A 资格被反驳但旧基线暂冻结；
A10 实际是约 85% 水解 PVA，不能无条件按纯 PVA homopolymer；A16/A17 同时存在 crosslink 和 graft；
A11 产物含 urethane/urea，不能假定唯一 bis-urethane。第四批 checkpoint 为 A19、A20、A21、A22、
A23、A24、A26、A27、A28、A29，前三批结构化记录无需返工。

### 2026-10-13 landscape v2 第四批续搜提示

向用户提供了针对当前 checkpoint 的 Batch 4 续搜提示词。要求继承现有五份 v2 文件，处理
A19、A20、A21、A22、A23、A24、A26、A27、A28、A29；不得重做、覆盖或关闭前三批记录，除非获得
新的更高等级原始证据。完成后预期 reviewed=40、pending=56、evidence cells=800，并更新相同五份文件
及 Batch 5 checkpoint。继续保持 chemistry contract、文献事实和 CrossParGen 代码适用性三者分离。

### 2026-10-13 landscape v2 第四批产物复核

第四批新增 A19、A20、A21、A22、A23、A24、A26、A27、A28、A29，累计 reviewed=40、
pending=56、evidence cells=800、change log=375、unresolved=427。40 个 ID 唯一且各有 20 字段；所有
结构化数组无完全重复。Excel 的 evidence/reviewed/change/source 与 unresolved/contracts 数据行为
800/40/375/42 和 427/40，与 JSON、checkpoint 完全一致；Markdown 中 Batch 2--4 与 Batch 5
checkpoint 均各出现一次。

本批仍无完整逐原子 chemistry contract，也未读取 CrossParGen 代码。新增的重要边界为：A27 原文
自身在 poly(propylene glycol) 与 polyethylene glycol/12 EO 间存在化学身份冲突，未解决前不应选为
测试；A28 先形成 Ca-alginate 离子凝胶再进行 ECH 共价处理，是混合制备过程；A29 必须区分直接
CS--EX 共价凝胶与另一个 acrylic acid/DEGDA IPN，不能合并成一个简单交联对。第五批 checkpoint
为 A30、A33、A34、A35、A36、A37、A38、A39、A40、A41，前四批无需返工。

### 2026-10-13 landscape v2 第五批续搜提示

向用户提供 Batch 5 提示词，继承现有五份 v2 文件并核验 A30、A33、A34、A35、A36、A37、A38、
A39、A40、A41。该批以 PBI、BPPO、CMPSf 等离子交换/分离膜化学为主，要求严格区分 N-alkylation、
acylation、GPTMS epoxide/siloxane 路径、benzyl-chloride amination 与 quaternization，逐项核实 formal
charge、counterion、离去基团及多步/竞争反应，禁止沿用通用“+2 bridge”模板。完成后预期
reviewed=50、pending=46、evidence cells=1000，并生成 Batch 6 checkpoint。

### 2026-10-13 landscape v2 第五批产物复核

第五批新增 A30、A33、A34、A35、A36、A37、A38、A39、A40、A41，累计 reviewed=50、
pending=46、evidence cells=1000、change log=574、unresolved=572。50 个 ID 唯一且各有 20 字段，
结构化数组无重复；Excel 的 evidence/reviewed/change/source 与 unresolved/contracts 为
1000/50/574/52 和 572/50，与 JSON 和 checkpoint 一致，Markdown Batch 2--5 及 Batch 6 checkpoint
均各出现一次。

本批仍无完整逐原子 chemistry contract 或代码级适用性验证。关键纠错为：A36 的旧 DOI 实际属于
无关的 bipolar-membrane water-dissociation 论文，不能作为 BPPO--TMHDA 的证据；A35 原文明确称
N-alkylated crosslink site 不带电，磺化 PBI/KOH 的离子与 counterion 状态必须另行建模；A34 的
PBI--GPTMS 是多步 epoxide/siloxane 无机网络而非单一简单桥；A38 是复合体系而非明确的纯 BPPO--EDA
二元网络；A39--A41 的 +2 仅在双端三级胺均完成季铵化时成立，单端和残余状态不能忽略。第六批
checkpoint 为 A43、A45、A46、A48、A50、A51、A52、A53、A54、B01。

### 2026-10-13 landscape v2 第六批续搜提示

向用户提供 Batch 6 提示词，核验 A43、A45、A46、A48、A50、A51、A52、A53、A54、B01。该批横跨
CMPSf--DABCO 季铵化、HTPB--TDI urethane、PDMS--TEOS siloxane condensation、acrylic--HMMM
多通道固化、polyimide--diamine 竞争性的 ring opening/grafting/crosslinking/etching，以及 PE--DCP
直接自由基 C--C 交联。要求分别核实是否存在独立保留的 linker、产物是否唯一、formal charge/
counterion、挥发/离去产物和实验配方分布，禁止把 B01 或 HMMM 强行写成唯一离散双官能桥。完成后
预期 reviewed=60、pending=36、evidence cells=1200，并生成 Batch 7 checkpoint。

### 2026-10-13 landscape v2 第六批产物复核

第六批新增 A43、A45、A46、A48、A50、A51、A52、A53、A54、B01，累计 reviewed=60、pending=36、
evidence cells=1200、change log=774、unresolved=725。60 个 ID 均唯一且各有 20 字段，结构化数组
无重复；Excel 的 evidence/reviewed/change/source 与 unresolved/contracts 为 1200/60/774/62 和
725/60，与 JSON/checkpoint 一致，Batch 6 正文与 Batch 7 checkpoint 均只出现一次。

本批仍无完整逐原子 chemistry contract 或代码适用性验证。关键纠错包括：A50 的 PDA 在原文中是
p-phenylenediamine，旧数据混入了 1,3-diaminopropane；A48 旧字段含无关的 glycidyl/polysaccharide
模板；A46 Figure 2 是 FPS analogue，不能当作完整 PDMS--TEOS 产物集合；A50--A54 的 polyimide
处理均可能有 grafting/crosslinking/etching 竞争，不能强制唯一桥；B01 的 DCP 是引发/固化体系而非
保留 linker，旧 ReaxFF/全原子模拟说法也不受所引 1992 实验论文支持。第七批 checkpoint 为 B02、
B03、B04、B05、B06、B07、B08、B09、B10、B11。

### 2026-10-13 landscape v2 第七批续搜提示

向用户提供 Batch 7 提示词，核验 B02--B11 的聚烯烃/电缆固化体系。要求区分 peroxide 仅作为
radical initiator、TAIC/TAC/TMPTMA/PETA/TMPTA coagent 可能参与并保留于分布式网络、VTMS graft
后的 hydrolysis/silanol condensation，以及 electron-beam 与 peroxide 路径；不得把配方组分一律
压缩成唯一 branch--linker--branch。还需记录 chain scission、grafting、branching、环化、挥发副产物
和交联位点分布，并核实旧的 reactive/all-atom model 与力场说法。完成后预期 reviewed=70、
pending=26、evidence cells=1400，并生成 Batch 8 checkpoint。

### 2026-10-13 landscape v2 第七批产物复核

第七批新增 B02、B03、B04、B05、B06、B07、B08、B09、B10、B11，累计 reviewed=70、pending=26、
evidence cells=1400、change log=972、unresolved=871。最初读取时主累计 JSON 仍是第六批副本，而
checkpoint、Markdown 和两个 XLSX 已是第七批；用户补下载后，主 JSON 更新为 batch=7，五份文件
恢复一致。70 个 ID 唯一且各有 20 个字段，结构化数组无完全重复或自然键重复；Excel 的
evidence/reviewed/change/source 与 unresolved/contracts 为 1400/70/972/72 和 871/70，且第六批
四个历史数组前缀的 SHA256 均与 checkpoint 记录一致。

本批 200 个证据字段由 abstract_only=61、not_resolved=90、inferred_from_source=30、
verified_primary_text=6、verified_bibliographic_only=10、contradicted_by_source=3 构成；仍无完整逐原子
chemistry contract，也无 CrossParGen 代码级适用性验证。关键纠错为：B02 原文使用
1,3-bis(t-butyl-peroxy-isopropyl)benzene 而非旧记录的 DCP；B06 的可访问摘要只写 unspecified
peroxide，不能确认 DCP；B11 是 Co-60 gamma irradiation under nitrogen，不含化学过氧化物；B08
仅在摘要层面以 IR 支持 TMPTMA 并入 EVA 网络，不能据此假定唯一三臂桥。B03--B10 多数只获得摘要，
并且 coagent graft、直接 C--C 交联、均聚、环化和 chain scission 的比例未解析，因此应继续保留为
provisional B，而不能直接转成 CrossParGen product-state 模板。第八批 checkpoint 为 B12、B13、
B14、B15、B18、C01、C02、C03、C04、C05。

### 2026-10-13 landscape v2 第八批续搜提示

向用户提供 Batch 8 提示词，继承现有五份 v2 文件并核验 B12、B13、B14、B15、B18、C01、C02、
C03、C04、C05。B 类部分要求分别解析 PP--TMPTMA 自由基接枝/断链、EPDM 可变 Sx 硫桥、
peroxide--TAIC 共剂网络、phenolic-resol 多组分固化，以及 polybutadiene--DCP 的直接 C--C 随机交联，
不得把 initiator、accelerator 或 cure formulation 当成唯一保留 linker。C 类部分要求明确其为单体与
多官能交联单体同步自由基共聚成网，反应位点是 monomer vinyl C=C 而非预存聚合物 C--H，也不得沿用
通用离去小分子或唯一 branch--linker--branch 模板；同时逐一核验 DOI 是否真正支持对应 MMA/HEMA/
MAA 与 EGDMA/TEGDMA/EGDA 体系及是否存在全原子模型。完成后预期 reviewed=80、pending=16、
evidence cells=1600，并生成 Batch 9 checkpoint。

### 2026-10-13 landscape v2 第八批产物复核

第八批主体数据已新增 B12、B13、B14、B15、B18、C01、C02、C03、C04、C05，累计数组为
reviewed=80、evidence=1600、change log=1081、unresolved=956、sources=82；两个 XLSX 的对应数据行为
1600/80/1081/82 与 956/80，且前七批 1400/972/871/70 四个数组前缀 SHA256 全部匹配。80 个 ID
唯一、每个 ID 恰有 20 个证据字段，完全重复和自然键重复均为零。

但主 `xpoly_landscape_verified_v2.json` 的根级摘要没有完成 Batch 8 收尾：`batch` 仍为 7，
`next_batch_ids` 仍列本批 B12--C05，`count_protocol.reviewed_count/pending_count` 仍为 70/26，缺少
Batch 8 状态/增量字段，`checkpoint_note` 也仍是第七批内容。独立 checkpoint 和 Markdown 正确记录
last_completed_batch=8、reviewed=80、pending=16，下一批为 C06、C07、C08、C09、C11、C13、C14、
C15、C16、D01。因此必须先做一次仅修根元数据、不修改累计数组的同步修复，再开始 Batch 9。

本批 200 个字段为 abstract_only=64、inferred_from_source=41、inaccessible_primary_source=28、
not_resolved=55、verified_bibliographic_only=10、contradicted_by_source=2；没有 primary-text/scheme/SI
级化学字段，完整逐原子合同和代码验证仍均为零。关键纠错包括：B13 的来源是 peroxide-cured EPDM
with sulfur coagent，并非独立 sulfur-only cure；B15 来源研究低分子 ENBH/resol 模型产物，不能证明
预存 EPDM 网络；B12 主要支持 iPP--TMPTMA grafting/branching 而非唯一 bulk bridge；B18 的 DCP
身份及旧 all-atom model 说法均未由所引光谱论文确认。C01--C05 已正确改写为单体/双官能单体同步
成网，反应位点是 vinyl C=C，无证据支持唯一桥或化学计量离去小分子；C04 实为 piCVD 共沉积膜，
C05 还需区分 L-lysine 非共价模板及 pH 依赖的 PMAA 电荷状态。

### 2026-10-13 Batch 8 根元数据同步提示

用户询问下一轮提示词时再次检查五份文件，主 JSON SHA256 仍为
`6b01ee71c171f8d8a6cc22237e284cfb943017e31e69b0c0252cf037bd96d694`，根级 `batch=7`、
`next_batch_ids=B12--C05`、count protocol 70/26 和旧 Batch 7 checkpoint note 均未修复。因此先提供
只更新 Batch 8 根元数据、保持六个累计数组内容和顺序不变并核验前后 SHA256 的纠正提示；在该文件
同步并重新复核前不启动 Batch 9，以免重复处理第八批。

### 2026-10-13 Batch 8 根元数据修复复核与第九批提示

用户重新提供的主 JSON SHA256 为
`33f9794c389414d1a8ecfbbbd2b66826f8c318cca1c1095f457e3ead29a5203d`。根级 `batch=8`、80/16、
Batch 8 状态和增量、checkpoint note 及下一批 C06、C07、C08、C09、C11、C13、C14、C15、C16、
D01 均已与独立 checkpoint 对齐；六个累计数组长度正确且无完全重复，允许进入 Batch 9。

Batch 9 提示要求继续按逐字段原始证据核验：C06--C09 是 MAA/4VP/AAm 与 TRIM/EGDMA/DVB/
MBAA 的同步自由基共聚；C11 必须核实旧 PNIPAM--EGDMA 全原子模型、DOI、实际 crosslinker 和力场；
C13 必须区分普通 DVB 共聚与后续 Friedel--Crafts hypercrosslink，并核实 Polymatic 及孔结构验证；C14
要保持 bis-vinylimidazolium 的永久电荷和 Br- 计量；C15/C16 要区分 NIPAM/VIM 主链聚合与随后/原位
dibromoalkane 季铵交联，核实单端/双端状态和 counterion；D01 是无预存 CRU 的 DGEBA--PACM
epoxy--amine step-growth D 类案例，需重点核验 2025 开源协议、反应模板、GAFF 参数和实验验证，不能
计入当前 product-state 模式覆盖数。完成后预期 reviewed=90、pending=6、evidence=1800，并生成最终
Batch 10 checkpoint。

### 2026-10-13 landscape v2 第九批产物复核

第九批新增 C06、C07、C08、C09、C11、C13、C14、C15、C16、D01，累计 reviewed=90、pending=6、
evidence=1800、change log=1265、unresolved=1032、sources=92。主 JSON、checkpoint 和两个 XLSX
计数一致，90 个 ID 唯一且各有 20 字段，无完全重复或自然键重复。前八批六个数组的紧凑规范化
JSON SHA256 全部匹配 checkpoint；本批改用 `separators=(',', ':')` 的哈希序列化方式，与早期批次
默认含空格的方式不同，数据本身未发生历史改写，但最终归档时应统一并记录哈希规范。

本批 200 个字段为 abstract_only=48、not_resolved=70、inferred_from_source=35、
verified_bibliographic_only=10、verified_primary_text=32、contradicted_by_source=5；完整 chemistry contract
和 CrossParGen 代码验证仍为零。关键结果：C09 所引工作是 Flory/Tobita--Hamielec 聚合动力学模型，
不是全原子网络；C11 是 GROMOS96 united-atom + SPC/E、SARW 预设网络拓扑，不是显式氢全原子反应
模拟；C13 摘要支持 Polymatic 原子级 HCP 模拟和孔结构/吸附比较，但 DVB 共聚与 VBC
Friedel--Crafts 阶段、删除原子和力场仍未核实；C14 原文支持预先合成的 +2
bis-vinylimidazolium/2Br- 交联单体再与 VIM 共聚，但双端转化及悬挂/环状态未知；C15/C16 的摘要
同时列 1,4/1,6-dibromoalkane 和 VIM/4VP，不能证明每个具体组合或双端定量转化。

D01 是本批最重要的引用纠错：该 DOI 实际研究 DGEBA--DETA（5:2），不是 PACM；使用基于
COMPASS/PCFF 的 Class II 势，不是 GAFF；以 LAMMPS bond break/create、2--10 A 捕获半径和短 MD
松弛构网，并验证密度、热导率和 Young modulus，但没有所声称的 Tg 验证。它仍属于无预存 clear-CRU
链的 D 类 future reaction-template benchmark，不能增加当前 product-state 模式覆盖数。最后一批为
D02、D03、D04、E01、E02、E03。

### 2026-10-13 Batch 10 文件状态复查

用户再次要求查阅五份累计文件，但文件仍保持已审计的 Batch 9 状态：checkpoint
`last_completed_batch=9`、reviewed=90、pending=6，主 JSON SHA256 仍为
`c0c26363bc1606a2a2a1bd1ab37627eed0068c19bb23ceb252386b1bbddb82a9`，Markdown 末尾明确写明
Batch 10 未执行。剩余 D02、D03、D04、E01、E02、E03 尚无新增证据，因此本轮没有重复生成审计
结论；需先执行最后一批并将五份更新文件下载到当前路径。

### 2026-10-13 landscape v2 最终 Batch 10 提示

向用户提供最终 Batch 10 提示词，核验 D02、D03、D04、E01、E02、E03。D02--D04 均属于无预存
clear-CRU 链的 epoxy thermoset reaction-template 边界，要求修复缺失 DOI、商业 D400/593 的组成分布、
PACM/D400/MXDA 身份、环氧--胺逐级状态、实际建模算法和力场，不得计入当前 product-state 模式。
E01/E02 要解析 alginate--Ca2+ 与 chitosan--TPP 的质子化、离子计量、水合及可逆配位，保持在非固定
共价 E 类；E03 要核实 DOI、真实聚合物/交联剂和 disulfide--thiol exchange 条件，并区分动态共价与
固定拓扑快照。完成后预期 reviewed=96、pending=0、evidence=1920、next IDs 为空。

提示同时规定：100% reviewed 只表示逐字段审计覆盖完成，不等于 100% primary-verified、chemistry
contract 完整或 CrossParGen 可实现；最终 checkpoint 必须保留全部 unresolved 和 evidence-grade
统计，并报告 legacy 分类、证据支持分类及软件覆盖三套不同口径，禁止用旧 96 候选数作为已验证可构建
体系数。最终综合结论应在 Batch 10 文件复核通过后另行生成。

### 2026-10-13 landscape v2 最终 Batch 10 产物复核

用户更新并再次提供五份累计文件后，最终批 D02、D03、D04、E01、E02、E03 已完成。checkpoint、
主 JSON、两个 XLSX 和 changelog 相互一致：reviewed=96、pending=0、evidence=1920、change log=1378、
unresolved=1063、closed unresolved=0，next batch/IDs 均为空。96 个 ID、1920 个逐字段证据单元、
1378 条变更和 1063 条 unresolved 均无完全重复或自然键重复，每个 ID 恰有 20 个证据字段。

最终证据等级为 abstract_only=444、not_resolved=520、inferred_from_source=494、
verified_bibliographic_only=96、contradicted_by_source=31、verified_primary_scheme=16、
verified_primary_text=213、inaccessible_primary_source=106；没有 verified_SI。主 JSON 的 98 个 source
对象在 XLSX 中展开为 101 行，是因为 E01 含两个、E02 含一个 corroborating source，并非来源遗漏。
checkpoint 中六个 Batch 9 前缀数组的紧凑规范化 SHA256 和六个最终全数组 SHA256 均重新计算匹配，
说明最后一批没有改写先前证据历史。

Batch 10 的 120 个字段为 verified_primary_text=47、not_resolved=16、
verified_bibliographic_only=6、inferred_from_source=13、abstract_only=36、
inaccessible_primary_source=2。D02 实为 DGEBA--D400/PACM 的 DREIDING/Polymatic 体系；D03 为
E51--commercial modified 593、DREIDING+Qeq；D04 为 DGEBA--MXDA、OPLS-AA+1.14*CM1A-LBCC，
均是无预存 clear-CRU 链的 D 类 thermoset reaction-template 案例，而不是当前 product-state 模式的
直接覆盖。E01 alginate--Ca2+ 和 E02 chitosan--TPP 是水合、可逆离子配位网络；E03 是 PNIPAM 或
PAAm 在合成时由 BAC/MBAA 成网并发生动态 disulfide--thiol exchange，均不属于唯一固定价键拓扑。

最终复核通过只意味着 96 个候选记录已经完成逐字段证据审计。严格口径下，完整 atom-mapped chemistry
contract 数仍为 0，CrossParGen 代码兼容验证数仍为 0，且 1063 个问题全部保持 open。因此下一步应是
基于当前证据生成最终分层综合报告和 benchmark 优先级，而不是把 96 当作已经验证可构建的体系数，
也不需要继续普通检索批次。

### 2026-10-13 xpoly landscape 独立对抗性复核

用户要求不再只接受 ChatGPT 生成的累计结论，而由 Codex 独立复核其准确性。本轮保持五份原始产物
不变，对 96 个 DOI 重新做注册元数据核验，并重点复查 pair identity、全原子建模范围、类别边界和
CrossParGen 软件适用性。96/96 DOI 均可解析，题名和年份未发现实质冲突，说明书目层总体可靠；但
1920 个字段中只有 229 个（11.9%）达到 primary text/scheme，完整 atom-mapped chemistry contract 和
CrossParGen 代码验证仍均为 0。

复核发现主 JSON 内部存在必须修正的规范冲突：`reviewed_records.proposed_record` 仍把 A01、A03、
A12、A25、A31、A32、A42、A44 标为 `current mode directly suitable`，并对 A47/A49 保留旧适用性
标签；同一文件的逐字段 evidence matrix 已统一改为
`software_compatibility_not_code_verified/not_resolved`。后续统计必须以后者为准，不能再把旧提议标签
汇总为已支持体系。

对代表性原文的复核进一步收紧了建模表述：A44 HTPB-IPDI 确有 fully atomistic + OPLS-AA SI 支持；
C10 是一个 BIS 连接四条 12-mer PNIPAM 的局部受约束网络子单元，不是完整 bulk gel；B17 的
cis-polyisoprene 模型很可能是 united atom，不应称 strict explicit-H all atom；A47 的 PDMS 动态建网
真实存在，但 explicit-H 分辨率仍需方法部分确认。A05/A06/A07 和 A42/A43 的多 pair 拆分由摘要明确
支持；A50 不受同 DOI 来源支持；C15/C16 不能凭组合式摘要证明每个具体配方和双端反应合同。

新增 `docs/xpoly_landscape_independent_reaudit_20261013.md` 和机器可读修正覆盖层
`docs/xpoly_landscape_independent_corrections_20261013.json`。最终口径为：96 个经书目核验并完成
逐字段状态登记的候选记录，不是 96 个已验证可构建体系。开发通用交联高分子构建器仍有充分的文献
空间和研究价值，但新增化学后端必须逐个补齐原子映射反应合同并通过端到端代码验证。

### 2026-10-13 证据分层最终综合报告和 benchmark ladder

在用户确认进入最终综合阶段后，新增
`docs/xpoly_evidence_tiered_final_synthesis_20261013.md` 和机器可读的
`docs/xpoly_benchmark_priority_20261013.json`。报告采用候选基线加五层证据模型：候选发现、书目身份、pair
identity、局部反应证据、可执行 atom-mapped contract、CrossParGen 端到端验证；严格区分 96 个候选、
89 个数据集标记为摘要直接命名的 pair、0 个完整 chemistry contract 和 0 个新增代码验证体系。

最终报告同时保留三种分类口径。原 checkpoint 基线为 A=55、B=18、C=16、D/E=7；审计后的
provisional labels 细分为普通 A=36、受限 A=18、引用不支持 A=1、普通 B=8、产物不唯一 B=10、
受限 B=1、C=15、D=4、E=3；软件覆盖则全部是 not code verified。19 个应用标签和 31 个 backbone
标签足以支持继续开发，但标签仍需规范化，不能据此夸大体系数量。

推荐的 15 项 benchmark 分为三层。Tier 1 为 A03 P4VP--1,4-dibromobutane、A44 HTPB--IPDI、A10
PVA--HDI、A32 PBI--DBX、A31 PEI--EGDE；Tier 2 扩展 Friedel--Crafts、天然多糖、Si/O 和 sulfur
bridge；Tier 3 扩展 simultaneous copolymerization、hypercrosslink、thermoset reaction template 和
dynamic coordination 边界。每项均记录 target mode 和 blocking gates，并统一要求 chemistry dossier、
原子守恒、参数覆盖、几何/引擎 QC、实验性质验证和第二台机器可移植复现。

最终研发建议是停止以新增候选数为主要指标，转而统计完成的 atom-mapped dossier、L4 可执行合同和
L5 端到端验证。首个实现优先 A03，以复用现有吡啶季铵化基础；A44/A10 用于检验同一 urethane
abstraction 能否跨主链复用。C、D、E 类应进入显式的新生成范式，不应用条件分支混入当前
product-state builder。

### 2026-10-13 chain-scaled 厚度系列运行状态复查

用户询问当前制膜任务进度。复查
`Sensitivity_Analysis_of_Thickness/chain_scaled_6_to_24` 后确认，6、9、12、15、18 和 21 nm 六套均有
最新 `completed.txt`，对应 `dry2d_completion_audit.json accepted=true`。21 nm 目录中仍有第一次尝试
留下的旧 `failed.txt`，但 2026-10-13 08:24 的成功标记和 accepted completion audit 已取代该旧失败状态。

24 nm（24 chains、288 crosslinkers）正在运行，已完成 24 条链装箱和 initial soft cleanup；cleanup 后
bond fail=0、missing parameters=0、piercing=0。当前处于未交联膜 `first_dry_annealing_11ns`，尚未进入
selector、正式成键、交联后修复或正式交联膜退火。检查期间 checkpoint 从 3313.4 ps 增长到
3355.3 ps，目标 11000 ps，约完成 30.5%，证明任务仍在推进。进程表未显示宿主任务是因为当前 Codex
命令运行于独立 PID namespace；运行状态应以持续更新的 checkpoint 和 GROMACS 日志为准。

### 2026-10-13 A03 P4VP--1,4-dibromobutane 输入合同初查

用户要求查看 Tier 1 A03 的 DOI、结构和候选 CrossParGen 输入。出版商记录为 Nishide、Deguchi 和
Tsuchida，*Complex Formation of Crosslinked Poly(4-vinylpyridine) Resins with Copper(II)*，BCSJ 49
(1976) 3498--3501，DOI `10.1246/bcsj.49.3498`。摘要明确写明 P4VP 用 1,4-dibromobutane 交联，但论文
重点是所得树脂对 Cu(II) 的络合；当前未取得全文反应图，因此摘要不能单独完成原子映射合同。

候选分子表示为 4-vinylpyridine `C=Cc1ccncc1`、1,4-dibromobutane `BrCCCCBr`。按双 SN2 季铵化
推导，CrossParGen 两端普通 CU 可写为 `[*:1]C(c1ccncc1)C[*:2]`，N-alkylated branch candidate 为
`[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`，保留 butylene linker 为 `[*:1]CCCC[*:2]`，完整两端桥的
retained product charge 为 +2。RDKit 解析和 CrossParGen port-role 推断均通过，后者得到 previous=1、
next=2、crosslinker=3；这只证明图语法正确，不证明 atom typing、RESP、bonded coverage 或生产建模已经
通过。

精确 A03 还缺少 bromide counterion 生命周期。当前 `target_system.py` 和 dry2d insertion 路径将带电
产物固定为 `CL`/chloride；如果直接执行候选命令，后续得到的是氯离子中和版本，不是文献中的 Br- 版本。
正式 benchmark 前必须增加可选 `BR` counterion、参数覆盖、两步反应中的 one-ended pendant state 和
完整双端桥原子映射，并从正文/反应图核实这些化学假设。

用户观察 A03 相对简单。讨论确认它确实适合作为首个新化学 benchmark：预存 P4VP 链、单一双官能
linker、唯一主要成键原子和明确的 +2/2Br- 计量，与现有吡啶季铵化 product-state 工作流距离较近。
这里的“简单”是相对于其他候选的实现复杂度，不等于已经生产就绪；仍必须处理单端
N-(4-bromobutyl) pendant state、不完全双端转化、Br- 后端和原始反应图核验。现有 selector、完整双端
linker 放置、RESP/LigParGen 和几何 QC 架构原则上可复用。

### 2026-10-13 A44 HTPB--IPDI benchmark 初查

用户继续检查 benchmark ladder 的下一项 A44。对应论文为 Tow 和 Maginn，
*Cross-Linking Methodology for Fully Atomistic Models of Hydroxyl-Terminated Polybutadiene and
Determination of Mechanical Properties*，*Macromolecules* 54 (2021) 4488--4496，DOI
`10.1021/acs.macromol.1c00228`。出版商摘要明确说明全原子 HTPB 预聚物熔体用 IPDI
固化；免费 SI 列出 bonded/nonbonded 参数，并说明非标准 OPLS-AA angle/dihedral。

进一步核验表明，该模型不应简化为单一二官能 HTPB 链与二官能 IPDI：作者先前的
HTPB 模型用 1:1 的二官能和三官能链，再现商业 HTPB 约 2800 g/mol 和平均 OH
functionality 约 2.5。公开方法说明 250 个端羟基按 O--O 最短距离成对，放置 125 个
IPDI，并用专门的交联最小化处理重叠和立体化学。因此 A44 的局部反应是明确且中性的
`polymer-O-C(=O)-NH-IPDI-NH-C(=O)-O-polymer`，但 CrossParGen 实现前需新增 terminal-reactive
site、二/三官能混合链集合、HTPB 1,2/cis-1,4/trans-1,4 微结构和 IPDI 立体化学合同。
它比 A03 难，但因已有全原子论文、SI 参数和可对照的 HTPolyNet 实现，仍是很强的第二
benchmark。

用户进一步确认 HTPolyNet 是否已实际构造该体系。答案是肯定的：HTPolyNet 2.15 将
HTPB/IPDI 作为官方 example 5，用 OB/TB/TBO/IPD 小片段构建二官能 DHT 和三官能
THT，随后执行端羟基--IPDI 的 urethane cure。公开示例报告 50 DHT + 50 THT + 125 IPDI、
约 5.6 万原子以及 238/250 个端点成键（95% cure）。因此 A44 不是无前例的新体系；
CrossParGen 实现它的科学价值在于使用自身的化学输入、RESP/LigParGen 或经核验的参数后端、
严格几何 QC 和便携包进行独立复现，并与论文/HTPolyNet 结果做 head-to-head 验证，而不应
宣称首次构建 HTPB--IPDI 全原子网络。

用户询问“T0 的案例”。核对最终报告后确认当前正式命名中没有 benchmark `T0`：
证据层级为 L0--L5，而 benchmark 优先级为 Tier 1--Tier 3。L0 只表示“候选发现”，
覆盖全部 96 条候选，不是一组已选 benchmark。如果用户指的是最高优先级 Tier 1，
则共 5 项：A03 P4VP--1,4-dibromobutane、A44 HTPB--IPDI、A10 PVA--HDI、
A32 PBI--dibromoxylene 和 A31 PEI--ethylene glycol diglycidyl ether。

用户确认前述 `T0` 是口误，实际指 Tier 1。因此后续审查将沿 Tier 1 顺序继续：
A03 和 A44 已完成第一轮输入合同初查，下一项为 A10 PVA--HDI，然后是 A32 和 A31。

用户希望通过 nohup 提交 Tier 1 五个体系的 CrossParGen 力场包制备任务。核对当前
`copolymer-input --auto-resp` 契约后确认，目前不应写出伪生产脚本：五个新体系的 L4
atom-mapped chemistry contract 和 L5 CrossParGen 端到端验证仍都为 0。A03 尚缺 Br-
生命周期和单端反应态；A44 需要 terminal-reactive 和二/三官能混合链；A10 尚需冻结 PVA
水解/序列、双端 urethane 映射和电荷；A32 尚需 PBI 精确质子化/掂36杂态与 Br- 计量；
A31 需要多胺价态和 epoxide 开环区域选择合同。nohup 只改变进程生命周期，不能补齐这些
化学语义。正确顺序应是逐套完成 dossier/atom map/最小拓扑探针，第一套优先 A03；
只在通过后才固化它的 nohup 生产脚本。

### 2026-10-13 A03 Br- 后端与首个 Tier 1 力场任务

用户指出 BOSS 5.1 本身可以给出 Br- 参数，因此 A03 不应继续因为“缺少 bromide
参数”而停留在概念层。直接核对本机 `/home/terry/Desktop/Software/boss/oplsaa.par`
确认，当前启用的 bromide atom-type record 是 402：`Br -1.0 4.28 0.71 Br-`；对应
GROMACS 单位为质量 79.904 u、电荷 -1、sigma 0.428 nm、epsilon 2.97064 kJ/mol。
注释掉的旧候选记录和后面的 free-energy 修订记录不作为本次正式来源，所选原始记录及
单位换算会写入审计。

本轮将 `opls_counterions.py` 从 chloride-only 泛化为受控的 `CL/BR` BOSS 5.1
counterion registry，同时保留原 chloride API 和旧审计兼容性。`copolymer-input` 新增
化学参数 `--counterion {CL,BR}`，默认仍为 CL；物种进入
`normalized_chemical_input.json`、charge constraints、target-system fingerprint、
生成力场的 `ions.itp`、坐标插入、墙距分类、拓扑计数、续跑 provenance 和 cleanup
物理上下文。Br- 使用 residue/molecule/atom name `BR` 和独立 atom type
`LP_BOSS51_BR`。旧 CL config hash 保持不变，避免仅因 schema 扩展使已有生产目录失效。

A03 首版明确采用 complete-bridge-only product-state 模型：普通 P4VP CU 为
`[*:1]C(c1ccncc1)C[*:2]`，季铵 branch 为
`[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`，保留的 butylene bridge 为
`[*:1]CCCC[*:2]`。每条完整桥净电荷 +2，因此 120 条交联剂对应 240 个 Br-。这套
表示的 RDKit/CrossParGen 端口推断和 target capacity 已通过真实前端探针；它是对完整
双端季铵化桥的明确建模假设，不声称实验中所有 linker 都双端反应。单端
N-(4-bromobutyl) pendant state 留给后续 reaction-conversion 扩展，不混入当前固定
120 条完整桥 benchmark。

新增 `scripts/benchmarks/run_a03_p4vp_dibromobutane_forcefield.sh` 和
`submit_a03_p4vp_dibromobutane_nohup.sh`。任务只执行 LigParGen/BOSS 全参数、
CrossParGen constrained RESP、严格 GROMACS probe 和不可变 `.cpgpkg` 导出，不自动
制膜。默认产物位于仓库同级
`xpoly_tier1_forcefield_packages/A03_P4VP_DBB/`，可用 `A03_WORK_ROOT` 覆盖。
证据边界和合同另记于 `docs/benchmarks/a03_p4vp_dibromobutane.md`。

恢复路径的最终核查还发现，旧的 geometry checkpoint target validator 和膜均匀性 QC
仍只识别 `CL`。现已让检查点显式绑定 `counterion_species`，旧审计缺字段时仅按历史默认
`CL` 迁移；`BR` 的坐标计数、拓扑计数和物理上下文必须一致。均匀性 QC 与通用拓扑
连通性默认排除集合也加入 `BR`，防止把溴离子误计为聚合物质量或网络原子。历史实验脚本
中仍写死 `CL` 的入口不宣称支持 A03；正式 dry2d 主路径、恢复路径与 cleanup 路径已经覆盖。

验证包括：A03 前端真实执行 `passed=True`；BR 插入、拓扑计数、电荷闭合和幂等复用；
BOSS record 402 数值和单位换算；counterion 进入 target fingerprint；默认 CL 回归；BR
geometry checkpoint 正确接受且错误物种被拒绝。最终完整测试为 655 passed、8 skipped，
`compileall`、`git diff --check` 和两个 benchmark shell 脚本的 `bash -n` 均通过。正式 QM
任务仍须以实际产出的 coverage、GROMACS probe 和 `.cpgpkg` 审计作为 L5 判据，不能把
“输入合同通过”误报为 L5 已完成。

提交 `d158859` 后尝试由 Codex 命令执行器代为启动 A03 长任务。任务已实际进入
LigParGen overlapping-fragment 处理，`copolymer_input_package_summary.json` 为
`passed=true`，并生成多组 BOSS/LigParGen 中间文件；但命令执行器会在调用结束后回收其
后台进程组，即使使用 `nohup` 或独立 session 也不能替代用户登录 shell 托管长任务。
因此当前不能宣称 `.cpgpkg` 已完成：归档文件尚不存在，也没有遗留 QM/LigParGen
进程。正式运行应由用户在普通终端执行
`bash scripts/benchmarks/submit_a03_p4vp_dibromobutane_nohup.sh`；现有工作目录可供
CrossParGen 按审计继续或确定性重建，不通过手工修改审计伪造完成。

用户要求在继续计算前直接核对 A03 的 SMILES。当前合同使用普通 P4VP 重复单元
`[*:1]C(c1ccncc1)C[*:2]`：两个主链端口之间是 `-CH(4-pyridyl)-CH2-`，芳环氮位于
主链取代点对位。反应后 branch state 为
`[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`，其中 `[*:3]` 是季铵化吡啶氮连接丁基桥的端口，
不是额外保留的原子。双端脱去 Br 后的 linker 为 `[*:1]CCCC[*:2]`，表示保留的
`-CH2-CH2-CH2-CH2-`。完整反应模型因此是两个 P4VP 吡啶 N 连接同一丁撑桥，产物净
电荷 +2，并保留两个 Br- 反离子。该表示只覆盖完整双端桥；单端季铵化但另一端仍为
`-CH2Br` 的 pendant 中间态不包含在首版 A03 benchmark 中。

继续核对各种 cap 时发现一项实现不一致。A03 的物理链端设置为 starting `H`、ending
`H`，即两个未连接主链端口各以真实氢饱和；它们属于最终 START/END residue。自动推断的
RESP 人工边界则为 left `CC[*:1]`、right `CC(C)[*:1]`，分别重现相邻 CU 在两个方向的
sp3 C-C 第一配位层，人工 cap 只用于 QM 边界并必须从最终电荷投影删除。

原代码虽然在 `automatic_resp_cap_assignment_audit.json` 中正确记录了上述方向性 cap，
但单 branching-index 的 crosslinked system 仍进入 legacy whole-CRU RESP builder；实际
生成模型继续使用固定 `CH3`，形成“审计正确、QM 输入错误”的 provenance 缺口。本轮将
`--auto-resp-cap` 明确绑定 cap-aware CU-state RESP builder。新增 A03 回归直接验证：START
为 `H/right-cap`，NORMAL 为 `left/right-cap`，END 为 `left-cap/H`，branch-linker product
两侧均用方向性 cap，并且每个模型的人工 cap 原子都出现在
`excluded_resp_cap_atom_ids`。因此此前被中断的 A03 临时目录不能作为正式结果，须由修复
版本在干净工作目录中重新生成。

为防止旧试运行留下的 fixed-CH3 `resp_models/` 被混入新 portable package，A03 运行脚本
将当前工作目录改为 `chemistry_work_capaware_v1`。旧 `chemistry_work` 保留为历史证据，
不删除、不续用，也不会进入新 `.cpgpkg`。

用户强调 starting/ending physical cap 与 RESP cap 本来就会不同。确认本轮发现的问题并非
要求两类 cap 相同：physical caps 描述真实长链两端并保留在 START/END residue；RESP caps
只是截断 QM 模型的人工邻接环境，拟合后删除。真正的缺陷是自动推断与审计已经选择
`CC[*:1]`/`CC(C)[*:1]`，但 legacy whole-CRU builder 实际仍向 QM 模型装入固定 `CH3`。
修复只保证“声明的 RESP cap == 实际 QM cap == 电荷投影中排除的 cap”，没有把 physical
H caps 改成 RESP caps，也没有要求二者结构一致。

用户希望现在即可 nohup 提交 A03，但必须等正在运行的 chain-scaled dry2d 批次完全结束
后才开始，避免两个工作流争用 GPU。该依赖属于外层任务编排，不进入 CrossParGen 化学或
模拟核心。新增 `run_a03_after_chain_scaled_membranes.sh`：它以 6、9、12、15、18、21、
24 nm 七个案例各自的 `completed.txt` 加批次 `batch_status.txt` 中的 `state=completed`
作为启动 A03 的双重条件。它不依赖已经陈旧或跨主机不可见的 PID；任何尚未完成案例出现
`failed.txt`，或总批次明确 `failed_or_interrupted`，都会 fail closed，不会抢先启动 A03。
独占 `flock` 防止重复等待/执行，状态原子写入 `a03_after_membrane.status`。

新增 `submit_a03_after_chain_scaled_membranes_nohup.sh` 作为唯一 nohup 提交入口，记录 PID
和合并日志。即时 A03 提交脚本仍保留，便于以后没有前置任务时使用；本次应使用延迟入口。
这保持了职责边界：CrossParGen 不新增“等待其它任务”选项，任务顺序由 shell 脚本管理。

用户进一步要求 A03 力场包成功后自动制备一套 10 nm 二维膜。延迟执行器现在串行执行两个
阶段：先运行 A03 LigParGen-full/RESP `.cpgpkg` worker，成功后再运行新增的
`run_a03_p4vp_dibromobutane_dry2d.sh`。后者先严格执行 `package-validate`，再构建
10 chains、DP150、120 条完整丁撑桥、10 nm 盒高的 dry2d；采用包内记录的 BR 反离子合同，
执行 topology、cleanup、正式退火和自适应能量搜索。膜输出独立放在
`A03_P4VP_DBB/dry2d_10nm/`。两个阶段由 shell 的 `set -e` 串行门控，力场或包验证失败时
绝不会启动制膜，从而与前置 chain-scaled 批次共同形成单 GPU 顺序流水线。

### 2026-10-13 A44 原论文交联方法与 A10 难点澄清

继续核对 Tow--Maginn 的 A44 HTPB--IPDI 原论文后，确认其方法不是 ReaxFF、可逆动态键或
MD 中逐步反应的“动态交联”。作者先对未交联 HTPB 熔体做长时间 NPT 平衡，再按羟基 O--O
最短距离贪心配对，把 IPDI 放在每对 OH 中点，一次性加入全部交联拓扑；随后用约 20000 次
FIRE 最小化消除重叠和高能键，再做 100 ns NPT 松弛。Supporting Information 还说明交联
最小化期间临时调整若干二面角和排斥核，之后恢复正式参数。后来的 HTPolyNet HTPB/IPDI
示例采用分轮 cure 并达到约 95% 转化，属于后续软件实现，不能倒推成原论文算法。

论文把真实商业 HTPB 的分布简化为两种预构建大分子：二官能线型 DHT 和三官能支化 THT，
约 1:1 混合以重现平均分子量约 2800 g/mol 和平均 OH 官能度 2.5。网络图上 DHT 是度数 2
的链段节点、THT 是度数 3 的支化节点、二官能 IPDI 是连接 OH 端点的边。THT 在固化前就
已经支化，并非由 IPDI 把普通 DHT 变成支链。因此 A44 更适合未来的“异构预聚物模板集合、
显式端基反应与任意官能度节点”模式，而非当前统一 CRU 线型链模式。

用户转向 Tier 1 第三项 A10 PVA--HDI。其化学桥相对清楚且中性：PVA-OH 与 HDI 两端 NCO
加成形成 `PVA-O-C(=O)-NH-(CH2)6-NH-C(=O)-O-PVA`，没有 counterion，HDI 也比 IPDI
更对称。主要障碍在主链合同：原实验使用约 22 kDa、85% 水解的商业 PVA，实质是含 15%
残余 vinyl acetate CU 的 vinyl alcohol/vinyl acetate 共聚链；原文没有给出 CU 顺序、
立构规整度或可直接复现的单链序列。要忠实建模必须先冻结序列生成规则、链长分布、可反应
OH 集合和交联度。实现层还需要完整映射 O--H 删除/N--H 形成与 O--C 成键、普通/反应后
PVA residue、完整桥/单端 HDI 状态，并建立未经文献提供的全原子力场与 RESP 电荷。若直接
采用 100% 水解的规则 PVA，可作为较简单的新 benchmark，但必须另行命名，不能冒充论文 A10。

用户决定先采用全部为 vinyl alcohol CU 的规则 PVA，从而绕开原论文 85% 水解共聚序列未知
的问题。真实 CrossParGen 前端探针验证以下 product-state 合同可接受：普通 CU
`[*:1]CC(O)[*:2]`，反应后 CU `[*:1]CC(O[*:3])[*:2]`，完整 HDI 衍生桥
`[*:1]C(=O)NCCCCCCNC(=O)[*:2]`。组合产物为中性的
`PVA-O-C(=O)-NH-(CH2)6-NH-C(=O)-O-PVA`，不需要 counterion；自动方向性 RESP cap
也成功覆盖 START、NORMAL、END 和 branch-crosslink product 四种状态。

据此新增 `run_a10_pva_hdi_forcefield.sh` 和 `submit_a10_pva_hdi_nohup.sh`，首个软件合同采用
10 chains、DP150 和 120 条完整桥，仅执行 LigParGen-full/RESP、严格拓扑探针和不可变
`.cpgpkg` 导出，不自动制膜。该规模用于与现有 benchmark 对齐，不来自原实验。证据边界记录在
`docs/benchmarks/a10_pva_hdi_simplified.md`：这是纯 PVA urethane chemistry backend probe，
CU 立构化学暂未指定，也不包含单端 HDI 悬挂态；不得标称为原论文商业 PVA 的逐字复现。
