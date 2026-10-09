# Adaptive Distance Window, 20 nm Isolated Test

This experiment keeps the 20 nm system181 uncrosslinked membrane, 10 chains,
DP150, 120 crosslinkers, and every existing selector topology hard gate fixed.
Only the upper endpoint-distance limit changes:

`50 A -> 55 A -> 60 A -> ...`, with the lower limit fixed at `10 A`.

The scan never falls back to topology-only selection. The first MILP-feasible
window is subsequently subjected to the normal all-atom linker build, geometry
repair state machine, original-force-field GROMACS EM, formal annealing, and
post-annealing QC in an isolated run directory.

Thickness is reported against fixed criteria chosen before the downstream run:

- strong thickness target: robust 0.5--99.5% z span >= 17.0 nm (85% of box);
- minimum reasonable interval: robust span >= 16.0 nm (80% of box);
- at least 14 of 15 z bins occupied;
- no more than one consecutive empty interior z bin;
- all existing bond, angle, piercing, wall, topology, connectivity, and
  original-force-field EM gates remain mandatory.

This directory contains only the driver and conclusions. Large runtime outputs
are kept under the already ignored
`experiments/layered_reachable_thickness_v1/20.0nm/` tree.

The completed selector, build/repair, interrupted 100 bar annealing, and
isolated 200 bar continuation results are summarized in [RESULTS.md](RESULTS.md).
The 65 A window was the first selector-feasible window, but the final 200 bar
post-EM robust z span was only 15.645 nm, below the predeclared 16.0 nm minimum.
