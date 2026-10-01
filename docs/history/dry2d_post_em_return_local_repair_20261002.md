# Dry2D post-EM return-to-local-repair audit (2026-10-02)

## Scope

This isolated experiment tests the proposed recovery branch for system091 and
system271 after an original-force-field GROMACS EM recreated local bond and ring
geometries that failed the hard QC gates. It does not modify the production
state machine and does not overwrite the earlier experiment outputs.

The tested sequence was:

1. take the failed original-force-field EM structure;
2. run the defect-directed local repair loop;
3. require bond, angle, piercing, wall, connectivity, and counterion checks to
   pass without soft-NPT;
4. run a second original LigParGen-full + RESP GROMACS EM with the dry2d
   two-wall contract;
5. repeat the complete hard QC.

## Results

| System | Return local loop | Local rounds | Local terminal | Second EM | Fmax (kJ mol-1 nm-1) | Second-EM geometry |
| --- | --- | ---: | --- | --- | ---: | --- |
| 091 | accepted | 1 | bond=0, angle=0, piercing=0 | grompp=0, mdrun=0, GPU used | 431.01025 | bond=7, angle=0, piercing=1 |
| 271 | accepted | 1 | bond=0, angle=0, piercing=0 | grompp=0, mdrun=0, GPU used | 489.34311 | bond=7, angle=0, piercing=1 |

Both return loops retained 240 counterions, the accepted dry2d wall contract,
and a single connected covalent network. Both explicitly recorded
`soft_npt_executed=false`.

### system091

The first and second EM failures identify the same local objects:

- crosslinker: `XLK 1502`;
- aromatic ring: `B07 1238`, atoms 18697--18702;
- piercing bond: 22743--22744, `OX6-CX11`;
- equilibrium bond length: 1.41 A;
- first-EM distance: 2.803569 A;
- second-EM distance: 2.799375 A.

The return local loop input SHA256 was
`a84a6f16297447e9f549ab49fd92477de46e53f525fc21c9060ead2eb1b27763`.
Its accepted terminal SHA256 was
`65794f47dd69fd60d13dde0de40d9a7ea226b10e019c2201e6edfdbd19a12371`.

Audits:

- `Different_Degree_of_Crosslinking/091/120_nve_limit_only_experiment/post_em_return_local_repair_1/nve_limit_only_experiment_audit.json`
  (SHA256 `0fdff88ccbd72549c4ce1a98bc29f9c5beb5948ab5363d64535f556463ea1814`)
- `Different_Degree_of_Crosslinking/091/120_nve_limit_only_experiment/post_em_return_forcefield_em_2/forcefield_em_validation_audit.json`
  (SHA256 `5c1e4f67b4e340a7eb00c6fc7b9f185ab764cbc0b9f13991635581fb2575ac9b`)

### system271

The first and second EM failures also identify the same crosslinker/ring pair:

- crosslinker: `XLK 1547`;
- aromatic ring: `N01 732`, atoms 13842--13856;
- first-EM piercing bond: 31011--31012, `OX7-CX13`;
- second-EM piercing bond: 31010--31011, `CX12-OX7`;
- equilibrium length for both C-O bonds: 1.41 A;
- first-EM failed C-O distance: 2.804318 A;
- second-EM failed C-O distance: 2.813006 A.

The side of the central `OX7` atom that crosses the same ring changes, but the
local crosslinker/ring conflict remains. The return local loop input SHA256 was
`580d7d4d278e0f93987b9029a5fd06ed82854fb5b142d4f5f12892535b08c2e8`.
Its accepted terminal SHA256 was
`74f18f5ae15a0937d1a83bc29a7ca9ba9c8c76f50a1433f68e8a5947d5c8d709`.

Audits:

- `Different_Degree_of_Crosslinking/271/120_nve_limit_only_experiment/post_em_return_local_repair_1/nve_limit_only_experiment_audit.json`
  (SHA256 `e9e661bd304fe9b9d45f5584d202a337d26c94d3b75d90d8b42f54e18e287f9b`)
- `Different_Degree_of_Crosslinking/271/120_nve_limit_only_experiment/post_em_return_forcefield_em_2/forcefield_em_validation_audit.json`
  (SHA256 `a7aa33120d7088b2b6af8a684c07da4717f7c4eae20eb112b541f31d4748be4e`)

## Interim decision before the fallback test

The local loop is effective as a geometric repair operation, but repeating it
without changing the local physical conflict creates a deterministic cycle:
local QC becomes clean, then the original force field recreates a long C-O bond
and a piercing event at the same crosslinker/ring pair.

These two structures are therefore not eligible for soft-NPT. The remaining
failure is localized rather than a clean geometry with collective area,
density, or stress imbalance. A soft-NPT stage could move the defect or delay
its detection, but it would not establish that the crosslinker/ring topology is
physically valid.

The next engineering investigation could therefore focus on that local pair:
verify the XLK placement and bonded graph, inspect whether the aromatic ring
lies between the two C-O branches, and test a topology-aware crosslinker
rotation/replacement or selector rejection before rerunning the
original-force-field EM. The hard bond and piercing gates must remain
unchanged.

## Requested bounded soft-NPT fallback

The user clarified the intended acceptance sequence: every terminal structure
must be validated by an original-force-field GROMACS EM; when a bounded local
repair/EM cycle repeats, a bounded soft-NPT fallback may be tested, but soft-NPT
itself is never the final validator.

An isolated helper, `crosspargen.dry2d_soft_npt_experiment`, was added without
connecting it to the production `dry2d-build` state machine. It refuses dirty
inputs, retains fixed z and the dry2d walls, couples pressure only in xy, uses
the existing `production_20260702_npt` LAMMPS profile for 100000 steps, restores
complete local QC if necessary, and writes a standalone audit. Both experiments
used 8 MPI ranks on 8 distinct audited CPU cores without serial fallback.

| System | soft-NPT | NPT local QC | Post-NPT local repair | Final original-FF EM | Fmax (kJ mol-1 nm-1) | Final hard QC |
| --- | --- | --- | ---: | --- | ---: | --- |
| 091 | 100000 steps, accepted | bond=0, angle=0, piercing=0 | 0 steps | grompp=0, mdrun=0, GPU used | 461.51166 | accepted |
| 271 | 100000 steps, accepted | bond=0, angle=0, piercing=0 | 0 steps | grompp=0, mdrun=0, GPU used | 492.91574 | accepted |

The final original-force-field EM structures both have bond fail=0, angle
fail=0, piercing=0, accepted wall clearance, 240 counterions, and one connected
covalent component. Their final GRO SHA256 values are:

- system091: `14c7d145f79d9ce806c3f6cba9d7f5fd947ce5ac69f02d887e716bd01cbf73c7`;
- system271: `3419ddc9922490c99777db7bbb764243414b61c06a1e97f8bbab6e0e75a62109`.

The fallback also exposed an important collective effect. The xy dimensions
changed from 6.14400 x 6.14400 to 9.48423 x 9.48423 nm for system091 and from
6.75820 x 6.75820 to 10.39464 x 10.39464 nm for system271. The xy areas are
therefore about 2.38 and 2.37 times their input values, respectively; z remained
exactly 10.00000 nm. This expansion is not a hard failure for the intended
workflow: the following 11 ns original-force-field formal annealing uses
semi-isotropic pressure coupling with 100 bar in xy, zero z compressibility,
`pbc=xy`, and the two GROMACS walls. It is therefore the stage responsible for
redensifying the membrane while preserving its target height.

Production integration should record the soft-NPT area change but need not
reject it solely for being large. The hard requirements at this boundary are
fixed z, complete local geometry QC, and a successful original-force-field EM.
Area/density recovery must then be demonstrated by the formal annealing and its
post-annealing QC. The original-force-field EM and all existing geometry gates
remain mandatory after the fallback.

Fallback audits:

- system091 soft-NPT audit SHA256:
  `ce3f8d92648764676d199bb2cc5da1d80a2aa08e24edfb329b91ad7d01513e78`;
- system091 final EM audit SHA256:
  `cfef6696fcc3229f73f287dae076833d2165405ad17dd07c4060873db4dd61e3`;
- system271 soft-NPT audit SHA256:
  `66fc75ec91dfdafa715bfe7f87676dc717b3d0633eabc8588b69991fcf96db37`;
- system271 final EM audit SHA256:
  `ca71c60c535f8e55213d42f0d7ad0245a026d3765dfc69310ec81a0de6efa6c6`.

## system271 soft-NPT trajectory duration analysis

The 100000-step system271 trajectory was analyzed to estimate a sufficient
fallback duration. A raw 1000 K trajectory frame is not directly comparable
with the production terminal because the production profile always performs a
final soft-CG minimization after NPT. Each sampled NPT frame was therefore
processed with the same soft bonded model, soft pair potential, dry2d walls,
and terminal CG minimization before it was submitted to the unchanged
LigParGen-full + RESP GROMACS steep EM and complete hard QC.

The LAMMPS global step counter includes 2613 initial CG steps. In the table,
`NPT steps` subtracts that offset; with a 1 fs timestep it is also the elapsed
NPT time in fs.

| LAMMPS global step | NPT steps | NPT time (ps) | xy length (nm) | GROMACS Fmax | Bond fail | Angle fail | Piercing | Accepted |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 2613 | 0 | 0.000 | 6.75820 | 497.32523 | 7 | 0 | 1 | no |
| 3000 | 387 | 0.387 | 6.83808 | 491.93100 | 7 | 0 | 1 | no |
| 4000 | 1387 | 1.387 | 7.03050 | 477.46185 | 7 | 0 | 1 | no |
| 5000 | 2387 | 2.387 | 7.19460 | 480.27200 | 0 | 0 | 0 | yes |
| 10000 | 7387 | 7.387 | 7.83233 | 472.95642 | 0 | 0 | 0 | yes |
| 20000 | 17387 | 17.387 | 8.72522 | 448.34229 | 0 | 0 | 0 | yes |
| NPT end | 100000 | 100.000 | 10.39464 | 492.91574 | 0 | 0 | 0 | yes |

All reported accepted samples also passed wall clearance, retained 240 Cl-
ions, and retained one connected covalent component. The three failing samples
reproduced the same local defect rather than unrelated thermal noise:
`XLK 1547` bond `CX12-OX7` crossed the `N01 732` aromatic ring and generated
the same seven failed bonds after original-force-field EM. The first sampled
accepted point is therefore 2387 NPT steps, while the previous 1000-step-spaced
sample at 1387 NPT steps still fails. The present trajectory resolves the
transition only to the interval `(1387, 2387]` steps.

For system271, 10000 soft-NPT steps are supported as a practical duration:
this is more than four times the earliest observed successful duration and the
7387-step sampled frame already survives the original-force-field EM. A
conservative production fallback can use 20000 steps until equivalent analyses
have been completed for the other systems. The observed system271 evidence
does not justify retaining 100000 steps, but it also does not justify using the
single-trajectory minimum of 2387 steps as a global default. No production
default was changed by this analysis.

Trajectory SHA256:
`2d1289814440ff4e96ae32637a7b7134aea4e6a742fd87b38da32bfa041c5327`.
