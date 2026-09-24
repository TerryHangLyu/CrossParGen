# Crosslinked LigParGen-full with constrained RESP

## Supported contract

The backend supports the existing two-ended residue-replacement/specbond
reaction model for single-CRU and ordered-multiblock polymers. It is selected
with:

```text
--force-field-backend ligpargen-full
--ligpargen-charge-source resp
```

`--auto-resp` stops after a complete force-field package. `--auto-dry2d`
implies RESP and continues through dry-film packing, pre-reaction cleanup,
balanced crosslink selection, reaction application, counterion insertion when
required, post-reaction cleanup, formal annealing, and final QC.

## Parameterization order

1. Build complete ordinary and reacted CRU-neighborhood molecular graphs.
2. Sample expanding LigParGen/BOSS fragments for every ordinary CU state,
   branch state, linker state, and branch-linker interaction.
3. Require at least two consistent overlap fragments. Atom/LJ assignments and
   each bond, angle, proper, improper, and 1-4 contract fail closed on missing
   or conflicting evidence.
4. Write numerical intra-residue and cross-residue RTP interactions and an
   exact special-bond registry. No Foyer or stock GROMACS bonded parameter is
   consumed by this backend.
5. Run CrossParGen constrained RESP and replace only RTP charges. BRANCH and XLINK
   charge totals are closed jointly to the declared crosslinked-product charge.
6. Run `pdb2gmx/specbond`; materialize exact special-bond parameters and permit
   a LigParGen bonded-class extension only when all sampled values are
   identical. Compare the resulting topology with the RTP and graph-derived
   1-4 set before dynamics.

## Validation evidence

The real executable smoke probe uses a PE-like CRU, an interior branch state,
and a two-ended linker in two
`START-NORMAL-BRANCH-NORMAL-END` chains. GROMACS 2024.5 wrote both expected
special bonds and completed `grompp` with zero missing bonded parameters. The
strict gate found zero RTP/topology or 1-4 mismatches and no stock GROMACS
bonded fallback. The implementation regression suite contains 319 passing
tests as of 2026-09-09.

This validates parameter completeness, source coherence, projection, and
workflow integration. It does not establish that every chemically novel
LigParGen torsion reproduces a junction-specific QM scan or experiment.
