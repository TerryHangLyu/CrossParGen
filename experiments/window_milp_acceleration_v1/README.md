# Window MILP acceleration isolation benchmark

This experiment reconstructs the difficult 20 nm system181 selector problem
without running packing, topology generation, LAMMPS, or GROMACS.

It compares the full global MILP model with deterministic reduced candidate
graphs. Every mature-selector edge is retained, and the remaining graph keeps
the nearest `K` alternatives for each endpoint and partner chain. A reduced
graph solution is accepted only by the unchanged production hard-gate
validator, so the experiment cannot create a false scientific acceptance.

To isolate the MILP from the older heuristic selector, the benchmark takes an
already audited 120-edge topology-only selection only as an endpoint-count and
chain-pair target skeleton. Candidate edges still come exclusively from the
original 10--50 Angstrom window graph.

The experiment does not modify production behavior. A failed reduced solve can
be followed by a larger `K` and ultimately the original full graph.

The pair-count-preserving attempt has an independent short time budget. Its
failure does not relax a scientific hard gate: the following global-reassignment
attempt still enforces the link count, endpoint uniqueness, per-chain quotas,
pair-count maximum, pair coverage, partner degree, branch quotas, sequence
spacing, and maximum unlinked run.

The optional feasibility objective replaces the edge-retention/distance
objective by a constant zero objective. This does not remove a constraint; it
tests whether stopping at the first hard-gate-feasible assignment is faster
than optimizing a nonessential preference.
