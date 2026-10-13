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

Use `scripts/benchmarks/submit_a03_p4vp_dibromobutane_nohup.sh` to start only
the force-field/package workflow. It does not launch membrane construction.
