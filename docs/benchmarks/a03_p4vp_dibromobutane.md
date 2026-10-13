# A03: P4VP--1,4-dibromobutane

## Evidence boundary

The benchmark source identifies pre-existing poly(4-vinylpyridine) and
1,4-dibromobutane as the crosslinking pair (Nishide, Deguchi, and Tsuchida,
*Bulletin of the Chemical Society of Japan* 49 (1976) 3498--3501,
DOI `10.1246/bcsj.49.3498`). The current CrossParGen contract models only
complete two-ended bis-quaternized bridges. The atom-mapped local product and
the `+2` charge/`2 Br-` stoichiometry are chemical inferences for that complete
bridge, not a claim that all experimental linker molecules reacted twice.
Pendant one-ended 4-bromobutyl states are outside this first benchmark.

## CrossParGen contract

- ordinary CU: `[*:1]C(c1ccncc1)C[*:2]`
- reacted branch CU: `[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]`
- retained linker: `[*:1]CCCC[*:2]`
- complete product charge: `+2` per linker
- counterion: two `BR` molecules per complete linker

The bromide model is the active BOSS 5.1 `oplsaa.par` atom-type record 402:
mass `79.904 u`, charge `-1`, sigma `4.28 A` (`0.428 nm`), and epsilon
`0.71 kcal/mol` (`2.97064 kJ/mol`). The selected counterion is stored in the
normalized chemistry, target fingerprint, generated `ions.itp`, insertion
audit, and resume validation.

## Chain and RESP caps

The retained physical chain termini are hydrogen capped:

- starting/left chain port: `H`
- ending/right chain port: `H`

These terminal hydrogens are part of the START/END residue states. They are
different from the artificial fragments used only to reproduce neighboring
polymer environments during RESP fitting. With `--auto-resp-cap`, A03 resolves
the directional RESP caps to:

- left boundary: `CC[*:1]`
- right boundary: `CC(C)[*:1]`

The start model uses `H` plus the right artificial cap, the end model uses the
left artificial cap plus `H`, and internal/branch models use both directional
artificial caps. Every artificial-cap atom is recorded under
`excluded_resp_cap_atom_ids` and removed from the retained charge projection.
Automatic caps force the cap-aware CU-state RESP builder; the legacy whole-CRU
builder with fixed methyl truncations is not a valid implementation of this
contract. The benchmark script therefore writes current chemistry intermediates
to `chemistry_work_capaware_v1`; an older `chemistry_work` directory, if present,
is historical evidence and is not reused or included in the package.

Use `scripts/benchmarks/submit_a03_p4vp_dibromobutane_nohup.sh` to start only
the force-field/package workflow. It does not launch membrane construction.

For the current single-GPU campaign, use
`scripts/benchmarks/submit_a03_after_chain_scaled_membranes_nohup.sh`. The
deferred workflow waits until all seven chain-scaled membrane cases have
completion markers and their batch status is `completed`, then runs these A03
stages serially:

1. build and validate `A03_P4VP_DBB_LIGPARGEN_RESP.cpgpkg`;
2. build a 10 nm dry2d membrane with 10 chains, DP150, and 120 complete
   crosslinkers (12 crosslinkers per chain);
3. run topology construction, geometry cleanup, formal annealing, and adaptive
   energy-saturation analysis.

The dry2d output is written below
`xpoly_tier1_forcefield_packages/A03_P4VP_DBB/dry2d_10nm/`. A failed membrane
predecessor, force-field task, or package validation prevents later stages from
starting.
