# Isolation results

The benchmark used existing audited selector inputs and wrote all generated
data under `/tmp`; no production run directory was modified.

## Main result

The strongest speedup comes from treating the fallback as a feasibility MILP.
The production hard gates already accept the first feasible assignment, so a
constant objective avoids optimizing edge retention and distance preferences
that are not acceptance criteria.

Deterministic candidate reduction provides an additional speedup. The reduced
graph retains every initial edge plus the nearest `K` alternatives for each
endpoint and partner chain. Failed reductions expand deterministically and can
ultimately fall back to the full graph.

| case | historical elapsed | first accepted graph | retained edges | isolated elapsed |
|---|---:|---:|---:|---:|
| system361 / 140 XLK | 633.995 s | K=1 | 6,080 / 45,000 | 1.33 s |
| system181 / 140 XLK | 642.620 s | K=1 | 6,921 / 44,412 | 1.37 s |
| system271 / 80 XLK | 655.992 s | K=1 | 6,593 / 44,648 | 7.66 s |
| system091 / 80 XLK | 690.841 s | K=2 | 13,392 / 45,000 | 48.43 s progressive total |

For system091/80, K=1 exhausted its 30 s global budget and K=2 then succeeded
in 17.34 s. This proves that a fixed small graph is not sufficient; progressive
expansion is required.

The system361/140 K=1 result passed all unchanged hard gates: 140 links, no
duplicate endpoint, exact branch quotas, per-chain branch quotas, minimum
sequence spacing 3, maximum unlinked run 9, chain-pair coverage 43, and minimum
partner degree 8. Two repeated runs produced the identical selected-edge SHA256
`8fcf7bf6c2be421be019527c036f7d43344ea65fe7a17299ab542caba5fd67c9`.

The full 45,000-edge system361/140 model with the feasibility objective also
finished in 3.83 s. Candidate reduction therefore helps, but removing the
nonessential optimization objective is the primary improvement.

A final full-graph check on system091/80 was even more decisive: all 45,000
edges solved in 2.36 s and passed the hard gates, while progressive K=1 then
K=2 reduction took 48.43 s because the K=1 subproblem consumed its budget.
Consequently, candidate reduction is not recommended as the default at the
current 45,000-edge scale.

## 20 nm correction

The earlier 20-minute 20 nm run stopped before the pinned selector had emitted
its initial selection report, so it had not yet entered CrossParGen's global
MILP. Candidate generation itself took less than one second. When isolated from
the old heuristic, the complete 33,884-edge MILP proved the current 10--50
Angstrom window plus all hard constraints infeasible in about 3.35 s. That case
is a physical/constraint-feasibility problem, not a slow MILP case.

## Periodic images

The selector already computes candidate distance with the xy minimum-image
convention and reimages bonded endpoints before pdb2gmx. In system361/140,
13,771 of 45,000 candidates (30.6%) cross an xy periodic boundary, as do 32 of
the final 140 links. Same-chain image links remain excluded. Supporting those
would require a periodic graph with lattice-translation labels and winding-rank
validation; a plain self-loop must not be counted as connecting another chain.

## Recommended production policy

1. Keep the existing scientific hard constraints and final validator unchanged.
2. Use the complete candidate graph with a constant feasibility objective for
   the global fallback; this is the simplest tested policy.
3. Do not optimize exact preservation of mature-selector pair counts as a
   primary objective. Global reassignment still enforces pair-count maximum,
   pair coverage, partner degree, and all other scientific hard gates.
4. Retain deterministic candidate reduction only as an internal fallback for
   substantially larger future graphs, never as a required user/server mode.
5. Record edge count, solver status, elapsed time, and final hard-gate metrics.

Production code was deliberately not changed in this isolation experiment.
