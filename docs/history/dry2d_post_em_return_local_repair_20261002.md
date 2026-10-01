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

## Decision

The local loop is effective as a geometric repair operation, but repeating it
without changing the local physical conflict creates a deterministic cycle:
local QC becomes clean, then the original force field recreates a long C-O bond
and a piercing event at the same crosslinker/ring pair.

These two structures are therefore not eligible for soft-NPT. The remaining
failure is localized rather than a clean geometry with collective area,
density, or stress imbalance. A soft-NPT stage could move the defect or delay
its detection, but it would not establish that the crosslinker/ring topology is
physically valid.

The next engineering investigation should focus on that local pair: verify the
XLK placement and bonded graph, inspect whether the aromatic ring lies between
the two C-O branches, and test a topology-aware crosslinker rotation/replacement
or selector rejection before rerunning the original-force-field EM. The hard
bond and piercing gates must remain unchanged.
