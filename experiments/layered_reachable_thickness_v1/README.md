# Layered reachable 20 nm isolation experiment

This experiment tests whether a 20 nm dry2d membrane can retain material
through the full z box without using distant endpoint pairs as direct covalent
links. It is deliberately separate from the production `dry2d-build` path.

The experimental contract is:

1. Divide eligible endpoints into ten z layers.
2. Enforce endpoint and crosslink-center quotas in every layer.
3. Require bridges across every adjacent-layer interface.
4. Materialize only new endpoint pairs at 10--20 A in current coordinates.
5. Rebuild and relax after each batch with the existing local-repair,
   multi-rank LAMMPS soft, and original-force-field GROMACS EM loop.
6. Reject a batch if xy expands by more than 5%, robust z span falls below
   85% of box height, fewer than 90% of z bins are occupied, or more than one
   consecutive interior z bin is empty.

## Observed 10-chain result

The accepted 40-, 80-, and 95-link batches are intentionally ignored by Git;
their auditable results remain under `20.0nm/` in the local experiment tree.

| Stage | final xy (nm) | robust z span (nm) | occupied bins | max empty run |
| --- | ---: | ---: | ---: | ---: |
| 40 links | 4.59822 | 18.71202 | 15/15 | 0 |
| 80 links | 4.60731 | 18.78461 | 15/15 | 0 |
| 95 links | 4.61790 | 18.94599 | 15/15 | 0 |

The 95-link structure also passed an unbiased 100 ps, 300 K,
original-force-field NVT check. Its robust z span changed from 18.94599 to
16.64633 nm (83.23% of the 20 nm box), all 15 bins remained occupied, and no
interior empty-bin run appeared.

This does **not** establish a valid 120-link result. With ten DP150 chains and
the existing exact chain/branch/pair constraints, neither the initial relaxed
source nor the accepted 80- or 95-link checkpoints admit a 120-link completion
whose remaining endpoints have z gaps of at most 20 A. Even without the new
layer quotas, the initial source first becomes feasible near a 60 A z-gap
allowance. Those distant pairs must not be converted directly into covalent
links.

The next scientifically valid comparison is a separately pre-relaxed source
with more chains **at the same crosslinker-to-chain ratio**. A 12-chain control
therefore requires 144 XLK, not 120 XLK: this preserves 12 crosslinkers and 24
reacted endpoints per chain (288 endpoints total, or 48 per branch class when
the six branch classes remain exactly balanced). A 12-chain initial packing
was generated successfully, but its pre-relaxation xy box is 31.394 nm, so it
cannot be used for contact-graph inference until the ordinary first-dry
densification is complete. Reducing xy alone cannot repair a missing local z
endpoint combination.

