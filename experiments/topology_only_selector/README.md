# Topology-only thick-membrane experiment

This isolated experiment removes the legacy 10--50 A endpoint-distance
eligibility window while retaining the existing selector topology hard gates.
The complete cross-chain candidate graph is required; distance remains an
audited diagnostic and is not an optimization score.

The production default remains `window`. Raw all-atom probes may explicitly
disable the 4 A pre-cleanup crosslinker bond guard so that the normal local
repair, original-force-field GROMACS EM, and segmented soft-NPT fallback can be
tested. Disabling that guard is not itself evidence that a membrane is valid.
Acceptance still requires all downstream geometry, topology, wall,
connectivity, annealing, and uniformity checks.

Generated `results/` and `full_runs/` directories are intentionally ignored by
Git.

## Complete-graph requirement and observed boundary

For 10 chains with 120 eligible endpoints per chain, topology-only selection
must expose all 648,000 interchain endpoint pairs. A nonzero `candidate_pool`
still truncates each endpoint to nearby candidates and is therefore not a valid
test of complete distance-independent eligibility. Selector provenance records
the policy, candidate-pool value, candidate-graph kind, and distance weight so
that such plans cannot be silently interchanged.

The isolated complete-graph probes selected 120 links while satisfying all
existing topology hard gates at 15.0, 17.5, and 20.0 nm. They did not produce a
structure eligible for formal annealing after the bounded local-repair loop:

| height (nm) | selected distance range (A) | outside 10--50 A | raw max linker bond (A) | final bond failures |
| ---: | ---: | ---: | ---: | ---: |
| 15.0 | 18.06--118.07 | 68 | 6.7311 | 4 |
| 17.5 | 7.78--147.47 | 73 | 8.3807 | 110 |
| 20.0 | 8.85--170.52 | 57 | 9.7883 | 181 |

All three final candidates had zero angle failures, zero ring piercings, zero
wall violations, and one connected covalent component. They still failed the
bond hard gate, so neither original-force-field production annealing nor final
uniformity acceptance was run.

A separate historical 17.5 nm probe used a 45,000-edge nearest-candidate pool,
not the complete graph. Its 6.4996 A raw linker bond was successfully repaired
by the local soft workflow, one 10,000-step soft-NPT segment, and the original
force-field GROMACS EM (`Fmax=447.09103`, with bond, angle, and piercing counts
all zero). That result demonstrates that a 6.1--6.5 A individual raw linker
bond is not automatically unrecoverable. It does not show that selecting many
arbitrarily distant endpoint pairs is viable.
