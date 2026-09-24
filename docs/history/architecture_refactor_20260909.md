# xpoly architecture and dry-film refactor, 2026-09-09

## Stable capability axes

xpoly records four independent choices in `capability_contract.json`:

- architecture: `single_cru` or `ordered_multiblock`;
- reaction: `non_crosslinked` or `residue_replacement_specbond`;
- force field: `foyer_gromacs_oplsaa` or `ligpargen_full`;
- geometry: `forcefield_package`, `single_chain`, or `dry_2d_membrane`.

The complete matrix is available with `xpoly-mainline show-capabilities`.
LigParGen-full is validated for non-crosslinked and supported two-ended
residue-replacement/specbond crosslinked products, for both single-CRU and
ordered-multiblock architectures. Crosslinked single-chain geometry remains
unsupported because it is not a meaningful product target; force-field-package
and dry-2D-membrane targets are supported.

## Geometry contract

`--box-height-nm` is the initial z box height and separation of the two z-wall
planes. It is stored in schema-v2 `target_system.json`, participates in the
resume fingerprint, and is propagated to the PolyConf source contract, packed
PDB/GRO box, GROMACS wall runs, InterMol/LAMMPS data box, and QC audits.
The final xy area and measured polymer thickness remain simulation outputs.

## Cleanup and annealing order

Both branches use the same generic cleanup engine:

1. Build the PolyConf chain(s), pack them, and generate a parameter-complete
   GROMACS topology.
2. Run `initial_packed_source` cleanup before the first formal dry anneal.
3. Run the validated first-dry EM, 11 ns anneal, and post-EM.
4. For a crosslinked target, run `pre_crosslink_source` cleanup before balanced
   site selection; after reaction, run the existing `post_crosslink_product`
   cleanup and network-connectivity gate.
5. For a non-crosslinked target, run `non_crosslinked_final` cleanup and then
   adaptive multi-cycle annealing until quenched potential energy saturates.

Cleanup profiles share numerical recovery code but use profile-specific graph
connectivity gates. Stage labels and source hashes prevent checkpoint reuse
between pre-anneal and post-anneal structures.

## LigParGen-full multiblock regression

The permanent snapshot under
`tests/data/ligpargen_full_multiblock_reference/` represents the real corrected
cap architecture with 9 repeats of a 16-CU CRU followed by 12 repeats of a
one-CU polyester CRU (`OCCCCCCO[*]` starting cap, H ending cap). It verifies:

- 19 residue states and 468 atom/state records;
- 471 explicit bonds, 889 angles, 1252 proper torsions, and 25 impropers;
- explicit cross-residue bond, angle, proper, and improper rows;
- 468 isolated LigParGen atom types and exact per-residue charge closure;
- 38 accepted overlapping fragments, at most 200 atoms each, with at least two
  consistent fragments required per accepted parameter.

## Module boundaries

- `capabilities.py`: capability enums and matrix;
- `cli_architecture.py`: indexed multiblock CLI normalization;
- `membrane_builder.py`: metadata-driven selector plan and all-atom reaction
  structure construction;
- `cleanup_engine.py`: reusable stage-profile cleanup and connectivity gates;
- `ordinary_dry2d.py`: final non-crosslinked packaging;
- `final_membrane_annealing.py`: non-crosslinked adaptive final annealing.

`system181_membrane.py` remains only as a compatibility facade for old scripts.
The current dry2d, reaction, and LigParGen production paths use generic modules.
