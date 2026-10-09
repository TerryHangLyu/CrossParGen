# Results

## Selector scan

The isolated scan kept the lower endpoint-distance limit at 10 A and changed
only the upper limit. Every existing topology hard gate remained active.

| Window (A) | Candidate edges | MILP result | Solver wall time (s) |
| --- | ---: | --- | ---: |
| 10--50 | 33,884 | infeasible | 0.164 |
| 10--55 | 35,365 | infeasible | 0.189 |
| 10--60 | 37,085 | infeasible | 0.175 |
| 10--65 | 38,522 | accepted | 1.747 |

The first feasible plan contained 120 links and 240 unique endpoints. It had
chain-pair coverage 40, minimum partner degree 7, maximum chain-pair count 5,
no same-chain links, and no branch, sequence-spacing, or maximum-unlinked-run
violations. The selected endpoint distances were 10.423--64.886 A (mean
23.616 A); 12 links exceeded 50 A.

## Build and repair

The normal all-atom build and current CrossParGen repair state machine were
run in the isolated directory. Two local-repair/original-force-field EM
attempts did not finish cleanly, so the existing segmented soft-NPT fallback
was entered. Its first 10,000-step segment was sufficient. Subsequent
original-force-field EM, wall, connectivity, bond, angle, piercing, and
planarity gates passed before formal annealing began.

The 100 bar formal annealing was stopped cleanly at a complete 7379.2 ps
checkpoint at the user's request. At that point the non-counterion 0.5--99.5%
z span was 17.184 nm, all 15 z bins were occupied, and the xy area was
25.753 nm2.

## 200 bar continuation

An isolated branch continued from the 7379.2 ps coordinates and velocities to
11 ns. It retained the original remaining temperature schedule, `pbc=xy`, two
z walls, semiisotropic coupling, zero z compressibility, and the Berendsen
barostat. The sole physical change was the in-plane reference pressure from
100 to 200 bar. The branch completed 3,620,800 steps and then passed an
original-force-field steepest-descent post-EM with Fmax 451.511 kJ/mol/nm.

| Metric | 7379.2 ps start | 200 bar MD end | 200 bar post-EM |
| --- | ---: | ---: | ---: |
| xy area (nm2) | 25.753 | 22.158 | 22.158 |
| 0.5--99.5% z span (nm) | 17.184 | 15.652 | 15.645 |
| 5--95% z span (nm) | 15.312 | 13.926 | 13.924 |
| occupied z bins (of 15) | 15 | 14 | 14 |
| maximum empty interior bins | 0 | 0 | 0 |

The trajectory shows that most z contraction occurred during the first
approximately 500 ps after switching to 200 bar: the robust span fell to about
15.67 nm while the xy box contracted. It then remained near 15.6 nm through
the remaining high-temperature hold and cooling stage. The final structure
still passed all chemical and geometric gates:

- bond and angle missing parameters: 0;
- bond failures: 0;
- angle failures: 0;
- piercing count: 0;
- planarity hard failures: 0;
- covalent network components: 1;
- wall-clearance violations: 0;
- minimum Cl wall distance: 1.430 nm;
- minimum covalent-network wall distance: 0.613 nm;
- all strict topology and spatial-uniformity checks: passed;
- uniformity metrics: thickness CV 0.0220, XLK xy5 CV 0.3964, XLK z10 CV
  0.2472, in-plane ratio 1.0123.

## Conclusion

The adaptive window can produce a chemically valid, connected, and spatially
uniform 120-link network, but it does not meet the predeclared absolute
thickness contract after the 200 bar continuation. The final robust span of
15.645 nm is below both the 17.0 nm strong target and the 16.0 nm minimum
reasonable threshold. Increasing the in-plane pressure compressed xy as
intended but did not force the network to occupy more z; z thickness instead
decreased. This result therefore does not justify changing either the
production selector distance window or the production pressure default.

Large outputs and the machine-readable audit are under:

`experiments/layered_reachable_thickness_v1/20.0nm/adaptive_distance_window_v1/`

The 200 bar XTC is:

`pressure_200bar_from_7379p2ps/formal_annealing_200bar.xtc`
