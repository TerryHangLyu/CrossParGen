# A10-derived benchmark: pure PVA--HDI

## Evidence boundary

The source A10 experiment used commercial Gohsenol NL05 with approximately
85% hydrolysis and an average molecular mass near 22 kDa. It was therefore a
vinyl-alcohol/vinyl-acetate copolymer with an unresolved CU sequence, not the
pure PVA represented here. This benchmark deliberately removes the residual
vinyl-acetate CUs to test the urethane chemistry backend against a single,
regular CU. It must not be reported as an atomistic reproduction of the source
material.

The source article is *Effect of crosslinking on the mechanical and thermal
properties of poly(vinyl alcohol)*, *Polymer* 41 (2000), DOI
`10.1016/S0032-3861(00)00287-1`.

## CrossParGen contract

- ordinary vinyl-alcohol CU: `[*:1]CC(O)[*:2]`
- reacted CU: `[*:1]CC(O[*:3])[*:2]`
- retained complete HDI-derived bridge:
  `[*:1]C(=O)NCCCCCCNC(=O)[*:2]`
- complete product charge: `0`
- counterions: none
- retained physical chain caps: `H` and `H`

The two branch oxygens connect to the two carbonyl carbons represented by the
linker ports, producing
`PVA-O-C(=O)-NH-(CH2)6-NH-C(=O)-O-PVA`. The ordinary CU retains O-H; the
reacted CU removes that hydrogen, while each linker nitrogen retains one
hydrogen. No leaving molecule is represented.

The first force-field target uses 10 chains, DP150, and 120 complete bridges
to match the standard CrossParGen benchmark scale. These counts are a software
test contract, not quantities taken from the experimental article. CU
stereochemistry is unspecified in this first backend probe. Complete bridges
only are modeled; dangling one-ended HDI states remain outside this version.

Run `scripts/benchmarks/submit_a10_pva_hdi_nohup.sh` to launch the
LigParGen-full/RESP parameterization and immutable package export. The script
does not construct a membrane automatically.
