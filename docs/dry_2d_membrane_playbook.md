# CrossParGen dry 2D crosslinked membrane playbook

## Status and scope

This document records the end-to-end procedure validated for system181 on
2026-08-20. It is the implementation baseline for dry 2D crosslinked membrane
construction in CrossParGen. The chemistry-independent sequence is established, but
portability must still be demonstrated explicitly on systems 271 and 361.

Validated system181 target:

- 10 polymer chains;
- 150 CUs per chain;
- 120 bifunctional crosslinkers;
- 240 cationic branch-linker endpoints in the polymer network;
- 240 chloride counterions;
- xy-periodic dry membrane with no z-periodic crosslinking.

## Non-negotiable invariants

1. Chemistry is prepared before membrane construction. RTP, atom types,
   bonded parameters, impropers, residue states, specbond rules, and charges
   must pass their own audits first.
2. PolyConf residue PDB atom names and port names must match the corresponding
   RTP definitions. Port naming must remain chemistry-independent, such as
   `CPL/CPR`, `NPL/NPR`, and `OPL/OPR`.
3. Polymer insertion must reject any placement with an atom below the lower z
   boundary or above the upper z boundary. xy periodicity does not permit z
   wrapping during dry-film construction.
4. Counterions are added after crosslink topology construction, not while the
   uncrosslinked source film is being built.
5. Crosslink selection is xy-periodic only. A short distance through z PBC is
   never a valid membrane crosslink.
6. Software termination is not evidence of a valid structure. Every stage is
   followed by explicit topology and geometry gates.
7. The final simulation structure uses membrane-consistent bonded z images.
   An xy-unwrapped copy is for visualization only.

## Validated construction sequence

### 1. Generate the chemistry package

Use CrossParGen chemical input to generate and audit:

- start, normal, branch/product, and end residue states;
- atom typing from complete CRU-neighborhood models;
- RESP charges from CU/state-level capped models;
- RTP, HDB when needed, force-field files, and specbond rules;
- internal and cross-residue improper assignments;
- exact residue and total-charge accounting.

Foyer supplies atom types. Exact GROMACS atom-type rows supply GROMACS bonded
classes, and the GROMACS force-field files supply bonded parameters. Generated
assignments using native GROMACS parameters are not provisional overlays.

### 2. Build PolyConf-compatible CU templates

Generate residue PDB templates with real atoms and explicit continuation port
atoms. Chemically equivalent CU states use one template and one RTP definition,
even when they occupy several equivalent positions in a CRU. The template must
not encode system-specific names such as `VP` when a generic state name is
available.

### 3. Build and insert uncrosslinked chains

Use PolyConf to construct each polymer chain, then use the strict insertion
logic to place all chains in the dry membrane box. Required checks are:

- exact chain count and CU count;
- PDB/RTP atom-name set equality;
- topology-coordinate atom-order agreement after `pdb2gmx`;
- no atom outside the box;
- no z-crossing bonded segment;
- exact uncrosslinked topology and charge.

### 4. Perform first dry relaxation

Run GROMACS EM followed by the established long dry annealing schedule. The
relaxed uncrosslinked film, not the raw packed box, is the source for crosslink
selection. For system181 the validated source was the 11 ns annealed film.

### 5. Select a balanced 2D crosslink network

Retain the complete v5 selector requirements rather than reducing selection to
nearest distance. The selector must enforce and audit:

- xy minimum-image distance only;
- no z-periodic crosslink;
- unique endpoints;
- preferential interchain linking;
- exact per-chain endpoint quotas;
- chain-pair diversity and coverage;
- local and global z balance;
- xy and z spatial-bin balance;
- sequence-bin limits and minimum sequence separation;
- deterministic output for a fixed seed.

For the validated system181 candidate, all 10 chains had 24 endpoints,
`chain_endpoint_cv=0`, all 45 chain pairs were represented,
`min_partner_degree=9`, and `chain_pair_max=4`.

The selector plan is generated once per candidate and then passed unchanged to
the all-atom builder. Reuse requires matching source-GRO SHA256, selector
configuration and seed, candidate index, geometry/PBC mode, selector source
SHA256, and output hashes. A stale plan is never silently accepted. Local
topology refinement stops after a bounded consecutive-no-improvement interval;
large exact branch-quota problems can enter MILP directly. An empty or
incomplete heuristic result also goes directly to a global MILP using the
requested number of links and balanced endpoints per chain, not the seed's
counts. The dry2d chain-pair cap is the greater of 5 and the ceiling of
endpoints-per-chain divided by possible partners per chain. The planner,
selector, and final topology QC use the same cap. Every MILP result is
accepted only after all existing endpoint, per-chain, branch, sequence-gap,
chain-pair, and partner-degree hard gates have been revalidated.

The default `--selector-distance-policy window` first attempts the 10--50 A
endpoint window, then allows a topology-only retry after infeasibility or
rejection by hard gates. Use `--selector-distance-window-a 10 65` for a custom
interval (angstroms), and `--selector-distance-policy strict-window` to forbid
any retry without the distance constraint. The `topology-only` policy starts
without a distance window and cannot be combined with explicit bounds.
Infeasibility concerns the attempted candidate graph and constraints, not
every possible geometry. Solver timeouts, other solver errors, and invalid
inputs do not trigger automatic topology-only retry. Attempt statuses and the
effective policy are written to `selector_resolution_audit.json`; changing
the requested distance window prevents reuse of a plan made with another
window. Topology quotas remain hard and `bulk3d` keeps its own 3D selector.

### 6. Apply the reaction and build topology

For each selected pair:

1. change both precursor residues to the post-reaction branch state;
2. place the two crosslinker attachment atoms near the two branch attachment
   atoms using the real physical coordinates;
3. temporarily adjust recognition images only when needed by `pdb2gmx`;
4. run `pdb2gmx` with the generated specbond rules;
5. restore the physical insertion coordinates in topology order;
6. append graph-derived cross-special-bond impropers;
7. check every expected special bond and improper;
8. add the exact number of counterions required by the network charge;
9. run `grompp` and parameter-completeness gates.

For dry2d, chloride z coordinates are sampled only in
`[DRY2D_COUNTERION_PLACEMENT_MARGIN_NM, box_z -
DRY2D_COUNTERION_PLACEMENT_MARGIN_NM]`, currently `[0.25 nm, box_z-0.25 nm]`.
This placement margin is not the LAMMPS wall cutoff. The temporary
`wall/lj126` uses `epsilon=1.0 kcal/mol`, `sigma=1.0 A`, and
`cutoff=2^(1/6)*sigma=1.122462 A`, retaining only its repulsive-force interval.
Bulk3d remains fully periodic and samples the complete box. Counterion reuse
requires matching source/configuration/output hashes and wall-clearance
provenance. A stale dry2d ion population with exact GRO/topology counts is
removed and deterministically reinserted under the current policy; it is never
silently reused. The covalent network is centered before chloride placement,
and its z frame is frozen after insertion. Immediately before an `xy` LAMMPS wall
stage, a hard preflight reports mobile-counterion and covalent-network
violations separately. The independent 0.10 nm singularity guard rejects only
coordinates close enough to produce pathological wall forces.

Each dry2d XLK is first fitted to its two selected endpoints, then rigidly
rotated around the fixed endpoint-to-endpoint axis. Endpoint-target direction
feasibility is first evaluated for every selector candidate edge using the two
attachment distances and a shared direction-component interval. Impossible
edges are excluded before local search or MILP. Endpoint-target direction
selection then prioritizes the 1.5 A XLK placement margin before collision clearance;
the axial scan then minimizes z overflow and severe overlap without changing
the endpoints or internal distances. A placement with no feasible axial angle
fails the raw-build gate. After `pdb2gmx` reconstructs hydrogens, all final XLK
atoms must pass the same 1.5 A margin before counterions can be inserted.

System181 contains 120 `XLK`, 240 `B01`, 240 special bonds, and 240 chloride
ions. Decimal charge summation gives polymer charge `+240.000 e` and complete
system charge exactly `0.000 e`.

### 7. Run make_dry-style InterMol/LAMMPS cleanup

InterMol must read both the GROMACS coordinates and complete topology. Reuse
its generated bonded styles and parameters; do not reproduce the bonded force
field manually in LAMMPS.

The validated membrane profile uses:

- InterMol bonded parameters with LAMMPS `pair_style soft`;
- automatic accelerator selection: one MPI rank with `soft/gpu` or `soft/kk`
  on a supported NVIDIA build, otherwise 8 CPU/OpenMPI ranks;
- `units real` and `atom_style full`;
- InterMol-derived bond, angle, dihedral, and special-bond styles;
- `pair_style soft 1.0` and amplitude 5.0;
- z walls;
- initial CG minimization;
- 1000 K, xy-coupled NPT for 200 ps with a 1 fs timestep;
- final CG minimization.

Out-of-box coordinates from periodic x/y representations are diagnostic at
LAMMPS `read_data` time. Extreme MIC bonded distances are the hard
communication gate. LAMMPS must finish with no lost atoms, missing bond atoms,
nonnumeric values, or dangerous neighbor builds.

The accelerator choice, primary and CPU-fallback executables, native CUDA
architectures, requested GPU architecture, CPU/GPU rank counts, Kokkos host
threads, and any automatic GPU-to-CPU runtime fallback are recorded in
`lammps_stage_audit.json`.

For the CPU path, CrossParGen performs stage-local rank placement rather
than inheriting `OMP_PROC_BIND`/`OMP_PLACES` from an outer resource script.
Each rank is pinned to a different reserved physical core before LAMMPS starts.
The live `Cpus_allowed_list` records are checked in
`lammps_rank_affinity_audit.json`; the same check applies after an automatic
GPU/KOKKOS-to-CPU fallback. A CUDA-linked LAMMPS executable is never reused as
the CPU fallback. These child-process settings do not modify the
OpenMP configuration subsequently used by GROMACS.

### 8. Run local-first CrossParGen geometry repair

Post-crosslink dry2d cleanup does not start with the historical 200,000-step
make-dry soft-NPT. Run the established CrossParGen loop first:

```text
all-bond piercing and parameter-aware bond QC
-> if dirty, one bounded soft-potential xy box/relax with fixed z and walls
-> push pierced ring / local bonded repair
-> bonded-image repair
-> short InterMol/LAMMPS soft relaxation
-> ordinary GROMACS EM
-> if rejected, run local repair once more and perform a second GROMACS EM
-> checkpointed 10,000-step soft-NPT only if the local/EM loop remains stuck
```

Piercing detection includes every covalent bond, including C-H bonds. LAMMPS
soft relaxation is expected to repair temporary bond strain introduced by a
geometric ring move. Post-crosslink dry2d permits at most two outer
local-repair/GROMACS-EM attempts. The second rejected EM terminal receives a
bounded local repair and then transfers to segmented soft-NPT recovery; legacy
force and residual fallback helpers cannot silently add a third EM. This limit
does not truncate the bounded
internal operations of one local-repair call and does not change bulk3d or
pre-crosslink cleanup.

### 9. Restore 2D bonded images

The generic cleanup loop can temporarily use xyz periodicity. Before accepting
a membrane result:

- unwrap every bonded component consistently along z;
- restore at least the original membrane z extent;
- recenter the slab;
- confirm no direct z-crossing bond and no out-of-box atom;
- run the final GROMACS EM with `pbc=xy` and z walls.

All GROMACS stages with `nwall > 0` are guarded by the shared
`crosspargen_gromacs_dry2d_wall_v1` contract. The runtime topology must include
`crosspargen_wall_atomtypes.itp` after `forcefield.itp` and before the first
`[ moleculetype ]`; recursive inspection must find exactly one matching
`W W 0.0 0.0 A 0.3190 0.6500` definition. Missing, duplicate, or conflicting
definitions fail before expensive LAMMPS work and are checked again immediately
before `grompp`. This GROMACS 12-6 wall definition is not the LAMMPS WCA wall.
Old `xpoly_wall_atomtypes.itp` staging is migrated deterministically.

Skipping this step can produce a numerically valid xyz-periodic structure that
is visually and physically wrong for a 2D membrane.

Bonded-image detection must run even when the temporary cleanup box is equal
to or larger than the original membrane box. Box contraction is not a valid
proxy for image wrapping. Rebuild z coordinates by traversing the topology
graph with minimum-image z bond vectors, then validate bonds with xy minimum
images and direct z distances. Using z minimum images in this final check would
hide the exact defect this stage is intended to remove.

### 10. Apply final hard gates

The final structure is accepted only when all conditions pass:

- missing bond and angle parameters = 0;
- missing expected special bonds and impropers = 0;
- bond failures = 0;
- angle failures = 0;
- all-bond ring piercings = 0;
- GROMACS `Fmax < 500 kJ mol-1 nm-1`;
- z-crossing bonds = 0;
- out-of-box atoms = 0;
- complete aromatic-ring planarity failures = 0;
- exact crosslink and counterion counts;
- after excluding free counterions, exactly one covalent connected component
  covers every non-ion atom;
- every bifunctional `XLK` has exactly two external covalent bonds.

Run the connectivity gate on the production `final_2D_em.gro`. Generate an
xy-unwrapped GRO only as a derived visualization artifact; never make that
display copy an input or prerequisite for production validation.

For an explicitly audited CPU-only intermediate repair, reciprocal-space
meshes may be replaced by Coulomb/LJ cut-offs to return a soft-clean structure
to the ordinary force-field basin. This is not acceptance evidence. The final
`pbc=xy` EM must still use the production PME settings and pass every hard
gate. Preserve the default/GPU repair profile unchanged.

Local aromatic improper distances above 0.25 A are retained as warnings when
all complete aromatic rings remain planar. OPLS impropers have finite
stiffness, and steric or network strain can tilt a substituent without breaking
the aromatic ring. Missing improper parameters and clearly folded complete
rings remain hard failures.

## Failures and lessons from system181

1. Hard-coded historical residue names cannot be reused as a generalized
   builder. Residues and attachment atoms must come from CrossParGen metadata.
2. Matching PDB/RTP atom-name sets is necessary but not sufficient; topology
   coordinate order must also be validated.
3. Binary floating-point accumulation produced a false residual charge of
   approximately `-1.24e-11 e`. Charge audits now use decimal arithmetic.
4. The original make_dry soft-NPT stage completed normally but its first
   GROMACS EM still had 52 bond failures and 8 piercings. Engine success alone
   was therefore insufficient.
5. The CrossParGen repair loop removed every bond and piercing failure, but temporary
   xyz periodicity changed bonded z images. Explicit z-image restoration was
   required before final membrane EM.
6. A universal 0.25 A improper hard gate was too strict. Complete-ring
   planarity is the chemically meaningful hard test; substituent improper
   deviations are separately audited.
7. QC must resolve force-field files from the actual `forcefield.itp` include,
   not assume a local directory named `10Q5.ff`.
8. Graph connectivity is a required post-crosslink gate. Excluding chloride,
   system181 has one 32,360-atom connected component and no isolated atom.
9. Parallelism is workload-dependent. Independent bond-ring geometric tests
   benefit from multiple cores; a 32k-node connectivity BFS is faster and more
   deterministic in one process.

## System181 evidence

Run directory:

`runs/system181_make_dry_cleanup_20260820/formal/`

Primary evidence:

- `final_2D_em.gro`: accepted simulation structure;
- `topol.top`: matching topology;
- `final_2D_em_xy_unwrapped_visualization.gro`: visualization-only copy;
- `final_2D_cleanup_audit.json`: consolidated hard-gate result;
- `final_network_connectivity_audit.json`: non-ion graph connectivity;
- `CLEANUP_REPORT.md`: concise numerical report.

Final validated values:

- `Fmax = 431.944 kJ mol-1 nm-1`;
- bond failures = 0;
- angle failures = 0;
- all-bond piercings = 0;
- z-crossing bonds = 0;
- out-of-box atoms = 0;
- complete-ring planarity failures = 0 / 1500;
- maximum complete-ring out-of-plane distance = 0.077 A;
- non-chloride components = 1;
- sole component size = 32,360 / 32,360 atoms;
- malformed or dangling XLK residues = 0 / 120.

Final GRO SHA256:

`b9ef314d4321df1b250b2d9ef722706de9664a7fd32ad982f6834faa1b3cb0b5`

## Required portability regression

Before declaring the membrane builder chemistry-general, repeat the complete
sequence for systems 271 and 361. Do not reuse system181 residue names,
attachment atom names, charge assumptions, or branching-index lists. Compare
the same stage audits and require the same hard gates. Any system-specific
exception must be represented as input metadata, not a conditional keyed by
the system name.

## Portability evidence: systems271 and 361

The required regression was completed under
`runs/dry2d_271_361_playbook_20260820/`. Both systems were newly built from
their audited chemistry metadata and passed the same sequence and hard gates;
historical 271/361 coordinates were not used as target starting structures.

| Result | system271 | system361 |
|---|---:|---:|
| Crosslinks / unique endpoints | 120 / 240 | 120 / 240 |
| Chain-pair coverage | 45 | 42 |
| Minimum partner degree | 9 | 7 |
| Maximum links per pair | 4 | 5 |
| Special bonds / cross-bond impropers | 240 / 240 | 240 / 240 |
| Polymer / neutral charge (e) | +240.000 / 0.000 | +240.000 / 0.000 |
| Chlorides | 240 | 240 |
| LAMMPS wall time | 0:29:43 | 0:25:29 |
| Final Fmax (kJ mol-1 nm-1) | 492.418 | 492.801 |
| Bond / angle / piercing failures | 0 / 0 / 0 | 0 / 0 / 0 |
| z crossings / out-of-box atoms | 0 / 0 | 0 / 0 |
| Complete-ring planarity failures | 0 / 1500 | 0 / 1500 |
| Non-chloride component size | 35,210 / 35,210 | 38,060 / 38,060 |
| Malformed or dangling XLK | 0 / 120 | 0 / 120 |

System361 provides a useful rejection example: its first ordinary EM was force
converged below 500 but still had 122 bad bonds and 20 all-bond piercings. The
combined geometry repair was therefore necessary; force convergence alone
would have accepted a chemically invalid structure.

Production soft-NPT inputs should write rotating LAMMPS restart files. The
current runner uses a 10,000-step interval and records the policy in JSON. If
LAMMPS has already written a complete final data file and engine termination
marker but the calling Python process is interrupted, use the `collect-lammps`
stage to validate, convert, center, and audit the existing result rather than
rerunning the trajectory. The collector must reject partial output.

Post-crosslink dry2d cleanup uses soft-NPT only as a fallback after the local
repair / original-force-field EM loop has failed twice. The fallback is segmented:
each round runs exactly 10,000 soft-NPT steps with the fixed z box and the
dry2d walls, performs terminal soft-CG and complete local hard-gate checks,
then runs an independent LigParGen-full + RESP GROMACS EM validation.  A round
passes only when the EM terminal has zero missing bond/angle parameters, zero
bond and angle failures, zero piercing events, valid wall clearance, the
expected counterion count, one covalent network, and Fmax below the production
limit. A failed EM terminal is not discarded. CrossParGen first applies the
bounded local repair loop to that actual EM output, verifies parameter coverage,
wall clearance, counterions, connectivity and fixed z, and only then uses the
repaired terminal as the next 10,000-step segment input. If that transition
cannot be made runtime-safe, recovery fails closed.

Every round is published transactionally below
`segmented_soft_npt_recovery/<physical-input-id>/iteration_NNN/`.  Only a
round with `completed_audit.json` can be resumed; an interrupted round is
preserved and rerun from the last complete terminal.  The old one-shot
100,000-step budget is retained as a fail-closed ceiling of ten segments.  If
none passes, cleanup fails with all hard gates intact instead of looping
without bound or accepting the soft-force-field structure directly.

For checkpointed GROMACS annealing, command provenance must come from the
stdout that actually wrote the final coordinates. An earlier attempt's command
can remain in an append-mode `annealing.log`; selecting it would produce a
contradictory CPU/GPU audit even though the structure is valid.

## Automatic restart planning

Normal production recovery repeats the original complete `dry2d-build`
command. Execution flags describe the stages that must eventually be complete;
they do not select a manual restart boundary. Before topology, coordinate, or
checkpoint files are moved or overwritten, CrossParGen scans the run directory
and writes `resume_plan.json`.

The plan treats the workflow as an ordered dependency graph: packing,
pre-anneal cleanup, first-dry EM/11 ns/post-EM, pre-crosslink cleanup, selector,
all-atom reaction, topology, counterions, post-crosslink LAMMPS, pre-EM repair,
final GROMACS EM/QC, formal annealing, post-annealing QC, and adaptive energy
search. Each stage is classified as `valid`, `migrated_valid`, `resumable`,
`stale`, `missing`, or `not_requested`. The first non-reusable stage is the
automatic restart boundary, and invalidation propagates to dependent stages.

A completed first-dry 11 ns run is validated from its input PDB hash, terminal
post-EM GRO, atom ordering, box/PBC contract, accepted audit, expanded topology
semantics, MDP semantics, and GROMACS wall contract. It does not need a live
checkpoint. An interrupted run needs an exact coordinate/state provenance
match; MDP and topology may use semantic hashes so comment/format changes and
the `xpoly_wall_atomtypes.itp` to `crosspargen_wall_atomtypes.itp` migration do
not force a restart. Physical parameter changes remain incompatible.

For the post-crosslink cleanup, a compatible completed LAMMPS result and its
freshly revalidated pre-EM geometry are reused, after which the workflow starts
at L-BFGS/steep and final QC. A completed formal annealing stage is likewise
reused when its input and terminal evidence remain compatible. If the target
contract is incompatible or semantic compatibility cannot be established, the
workflow fails before expensive execution rather than guessing. Manual
`--skip-first-relaxation` is reserved for debugging and legacy control.

The all-atom reaction product and pdb2gmx topology gate are also resumable.
Their reuse contracts bind the validated selector-plan fingerprint and target
fingerprint to the raw PDB/inventory/insertion-map hashes and to the coordinate
and expanded-topology hashes. Therefore `--execute-topology` means that a valid
topology must exist at completion; it does not force regeneration of one that
has already passed the same contract.

The topology reuse contract includes the complete local `#include` closure.
After `pdb2gmx`, the top-level topology and generated dependencies such as
`posre.itp` are published together as regular files, with nested relative paths
preserved. Conditional includes are not discarded merely because the current
MDP does not define their macro. Cleanup staging rebuilds the same closure in
its work directory and records per-file and aggregate hashes.

For legacy runs, `resume_plan.json` may classify an incomplete published bundle
as `migrated_valid` only when the topology-gate audit identifies an existing
probe topology whose SHA256 matches the recorded provenance and whose own
include closure is complete. The planner itself does not alter files. Once the
plan is accepted, topology reuse restores the trusted closure and writes
`topology_bundle_resume_migration_audit.json`. A missing probe, changed hash,
unsafe relative path, or untrusted symlink marks the topology stage stale and
selects that stage as the automatic rebuild boundary.

Resume decisions are executable contracts, not advisory text. Each stage also
has an action (`reuse`, `migrate_then_reuse`, `run_fresh_pre_em_qc`,
`resume_next_iteration`, `skip`, `rerun`, or `blocked`). The executor uses the same
counterion and LAMMPS validators as the planner and stops on a plan/runtime
disagreement instead of silently rerunning an expensive upstream stage.

Legacy pre-EM structures embedded in an unsuccessful cleanup audit are only
candidates. CrossParGen verifies their recorded path lineage and reruns the
current bond, angle, piercing, wall, composition, counterion, box, and network
checks. Only a passing candidate receives a separate
`pre_em_geometry_repair_audit.json`; a failing candidate becomes the input to
the next local repair round. The historical front-loaded 200,000-step formal
LAMMPS precleanup is superseded by the local-first policy and is not replayed.
Repair rounds are transactionally registered under
`geometry_repair/iteration_NNN`, so an interrupted next round resumes from the
last complete compatible checkpoint.

When a lineage-verified downstream pre-EM candidate or compatible transactional
repair checkpoint exists in a legacy run, the planner records
`superseded_pending_validation` with action
`validate_downstream_checkpoint`. The executor validates that downstream
structure directly and never replays the retired front-loaded formal LAMMPS
stage. A changed topology semantic hash, wall model, box height, atom mapping,
or composition still rejects the downstream candidate.

Formal annealing recovery distinguishes four independently validated results:
the 11 ns dynamics, formal post-EM, hard post-annealing geometry QC, and
dry-membrane uniformity QC. A completed dynamics result is reusable when its
input structure/topology, TPR, checkpoint, terminal GRO, segmented records,
target time, and post-EM evidence remain compatible. A missing or stale
uniformity result therefore selects a post-annealing QC boundary and does not
restart the formal `mdrun`. The accepted resume audit records zero formal
`mdrun` invocations for that recovery run.

Uniformity analysis is provided by
`crosspargen.dry_membrane_uniformity_qc`, including the functions formerly
loaded from an external `dry_membrane_qc_v5.py`. The wrapper under `scripts/`
uses a normal package import. Its provenance records the implementation module
and source SHA256, input GRO and optional crosslink-summary hashes, command
configuration, output TSV hash, return code, and finite metrics. No sibling
checkout, user-home path, or file-system search participates in runtime
selection. With `--uniformity-report-only`, threshold failures remain reported
results, while missing inputs, non-finite metrics, execution failures, and
invalid provenance remain hard errors.

## Size-aware topology-uniformity gates

The selector and final strict uniformity QC use the same topology-diversity
contract. The requested defaults remain 40 covered chain pairs and a minimum
partner degree of 7, but each is capped at the maximum reachable value for the
requested chain count and crosslink count. Audits record the requested,
maximum, and effective targets. Spatial uniformity limits are not relaxed by
this scaling.

## Linker-type initialization with deferred repair

All-atom dry2d construction first attempts the normal RESP-template/RDKit UFF
endpoint-constrained fit for every target orientation. If an endpoint target is
longer than 1.25 times the template endpoint-path contour length, that natural
fit is skipped because it cannot satisfy the geometric bound. If no natural fit
succeeds, CrossParGen selects a deterministic initialization from the linker
covalent-graph class. Flexible acyclic single-bond linkers use endpoint-anchored
axial affine placement. Cyclic, multiple-bond, short, or branched linkers use a
graph-distance-distributed endpoint displacement so the endpoint mismatch is
spread through the covalent graph. These initializations may be severely
distorted; that distortion is recorded rather than treated as acceptance or
failure.

The fallback is automatic and does not add a CLI mode. It is enabled for
`dry2d-build` and remains disabled for `bulk3d-build`. Only structural input
errors such as missing endpoints, non-finite coordinates, unknown bond atoms,
or a disconnected covalent graph fail before placement. A dry2d linker that
cannot fit inside the safe z envelope by endpoint-axis rotation is flattened
perpendicular to its fixed endpoint axis before cleanup. The raw-build audit
records classification, initialization strategy, contour bound, initial
strain, z-envelope handling, candidate attempts, policy version, and usage for
every linker.

Initialization is not acceptance. It only allows a strained initial geometry
to enter the existing local-repair and soft-potential state machine. The
unchanged topology, parameter completeness, bond, angle, piercing, wall,
counterion, connectivity, and GROMACS force-field EM hard gates determine
whether the product is usable. The A03 P4VP--1,4-dibromobutane isolation test
recovered 120 linkers from a maximum initial internal bond of 12.954 A and
finished with zero bond/angle/piercing failures and accepted force-field EM.
