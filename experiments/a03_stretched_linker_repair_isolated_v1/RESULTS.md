# A03 stretched-linker repair result

## Scope

This probe reused the accepted 10-chain, DP150 A03 pre-crosslink membrane and
its existing 120-pair selector output. It changed only the isolated placement
hook: both linker endpoint atoms were fixed at their selected targets and the
required extension was distributed affinely through the linker. The production
placement implementation and all acceptance thresholds remained unchanged.

## Initial structure

- All 120 linkers were placed and passed `pdb2gmx`/`grompp` topology creation.
- Source linker endpoint distance: 3.202 A.
- Target endpoint distance: 6.967--30.797 A (median 10.664 A).
- Affine endpoint scale: 2.176--9.619 (median 3.331).
- Initial maximum internal bond per linker: 3.020--12.954 A (median 4.541 A).
- Full pre-cleanup QC: 1103 bond failures, 1057 angle failures, and 65
  ring-piercing events.

The initial structure was therefore intentionally much worse than a normal
production input and was not accepted by pre-relaxation QC.

## Recovery path

The current post-crosslink cleanup state machine used:

1. directed ring/fragment geometry operations;
2. local bonded and periodic-image repair;
3. 8-rank LAMMPS soft minimization with xy box relaxation;
4. guided bond recovery and ring-anchor correction;
5. angle relief followed by another 8-rank LAMMPS soft minimization;
6. full pre-EM QC;
7. GROMACS force-field L-BFGS EM with `-ntmpi 1 -ntomp 8 -nb gpu`.

Segmented soft-NPT recovery was not required (`segmented_soft_npt_recovery =
null`). The first LAMMPS soft pass reduced the intermediate bond failures from
1373 to 1; guided recovery reached zero, and the angle restart produced a
pre-EM maximum bond length of 1.575 A with zero bond failures and zero piercing.

## Final acceptance

- Probe result: accepted.
- GROMACS L-BFGS: return code 0, target Fmax reached.
- Final Fmax: 97.992279 kJ mol-1 nm-1.
- Bond failures: 0; maximum bond distance: 1.593 A.
- Angle failures: 0; missing angle parameters: 0.
- Piercing events: 0.
- Missing bond parameters: 0.
- Planarity hard failures: 0.
- Wall violations: 0 for both covalent network and 240 Br- counterions.
- Network components: 1.
- XLK residues: 120, each with exactly two external covalent bonds.
- Final box: 5.98054 x 5.98054 x 10.0 nm.

The final structure is:

`work/package/cleanup_profiles/post_crosslink_product/workdir/final_lbfgs.gro`

with its self-contained topology at:

`work/package/cleanup_profiles/post_crosslink_product/workdir/topol.top`

## Interpretation

This single real-system experiment supports allowing an initially stretched
short linker to enter cleanup instead of requiring RDKit to produce a natural
endpoint-constrained conformation first. The general production policy now
classifies linker topology and chooses a deterministic initialization rather
than using initial bond or angle distortion as an acceptance gate. Structural
input validity and all final topology, geometry, wall, connectivity, and
force-field EM gates remain mandatory.

The validated behavior was subsequently integrated into `dry2d-build` as an
automatic linker-type initialization fallback. The production implementation
retains natural RDKit/UFF fitting as the first choice and leaves all downstream
hard gates unchanged.
