# A03 stretched-linker repair probe

This isolated experiment reuses the accepted A03 pre-crosslink membrane and its
120-pair selector output. It deliberately places each 1,4-dibromobutane-derived
crosslinker by anchoring both endpoint atoms and distributing the required axial
stretch over its internal coordinates.

The production crosslinker placement policy is not changed. The probe retains the
normal topology, counterion, wall, connectivity, geometry, LAMMPS cleanup, and
GROMACS force-field EM gates. Its purpose is to determine whether the established
cleanup state machine can recover an intentionally poor initial linker geometry.

Generated files belong under `work/`, which is ignored by Git.

The completed 120-link A03 probe is summarized in `RESULTS.md`. The isolated
probe passed all final hard gates without invoking segmented soft-NPT recovery.
That result subsequently justified the guarded automatic fallback now used by
`dry2d-build`; this probe remains the isolated evidence artifact for the change.
