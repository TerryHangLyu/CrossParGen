# A44-derived benchmark: F3 hydroxymethyl-PBD--IPDI surrogate

## Model scope

This benchmark is a deterministic software surrogate derived from the
HTPB--IPDI model of Tow and Maginn (*Macromolecules* 2021, DOI
`10.1021/acs.macromol.1c00228`). It is not an exact reconstruction of the
source model. The article used a 50:50 mixture of difunctional linear HTPB and
branched trifunctional HTPB, a 60:20:20 trans-1,4/cis-1,4/vinyl-1,2
microstructure, an isomer mixture of IPDI, and an OPLS-AA-derived parameter
set documented in its Supporting Information.

The current CrossParGen surrogate instead uses one homogeneous chain type:

- ordinary trans-1,4-PBD CU: `[*:1]C/C=C/C[*:2]`
- primary-OH CU: `[*:1]C/C=C(CO)/C[*:2]`
- reacted primary-OH CU: `[*:1]C/C=C(CO[*:3])/C[*:2]`
- representative S/R IPDI double-urethane bridge:
  `[*:1]C(=O)NC[C@]1(C)C[C@H](NC(=O)[*:2])CC(C)(C)C1`

Each 50-CU chain has primary-OH sites at zero-based chain positions 8, 24,
and 41. The chain contains 47 ordinary PBD CUs, three hydroxymethyl-functional
CUs, and two terminal hydrogen caps. Its composition-based molar-mass estimate
is 2796.7 g/mol, close to the 2800.69 g/mol mean of the source model. Ten F3
chains therefore provide exactly 30 reactive endpoints for 15
bifunctional IPDI molecules. This count is chemically required by the F3
contract and must not be replaced with the 120-crosslink setting used by
unrelated high-site-density benchmarks.

The package uses LigParGen-full with CrossParGen RESP charges. It is an
independent force-field realization and must not be described as reproducing
the source paper's OPLS-AA parameter set. The selected S/R bridge makes this
benchmark reproducible but does not reproduce the source IPDI stereoisomer
mixture.

## Nohup workflow

From the CrossParGen repository root, submit the sequential force-field and
10 nm dry2d workflow with:

```bash
bash scripts/benchmarks/submit_a44_f3_pbd_ipdi_nohup.sh
```

The force-field worker publishes and validates:

```text
../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE/
  A44_F3_HO_PBD_IPDI_SR_CU50_LIGPARGEN_RESP.cpgpkg
```

Only after that package passes validation does the pipeline start dry2d under:

```text
../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE/
  dry2d_10nm/run/
```

Monitor it with:

```bash
tail -f ../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE/\
a44_f3_forcefield_and_dry2d.nohup.log

cat ../xpoly_tier1_forcefield_packages/A44_F3_HO_PBD_IPDI_SURROGATE/\
a44_f3_forcefield_and_dry2d.status
```

The workers use exclusive locks and atomic status updates. A validated existing
package is reused, and the stable dry2d run directory supports audited automatic
resume after interruption.
