# A32-derived benchmark: neutral M-state m-PBI--p-DBX

## Evidence boundary

The source reaction scheme identifies an m-PBI-type repeat and
alpha,alpha'-dibromo-p-xylene (1,4-bis(bromomethyl)benzene, p-DBX). It also
shows sequential benzimidazole states rather than one universal crosslinked
product:

1. pristine neutral PBI;
2. an N-alkylated cationic intermediate with bromide;
3. neutral mono-N-alkylated PBI after HX loss (the `M` state);
4. further N-alkylation to a cationic dialkylated state.

This benchmark deliberately represents only state 3. It is not a model of the
state-4 cationic network or an experimental mixture of pristine, M, and
dialkylated sites.

## CrossParGen contract

- ordinary m-PBI CRU:
  `[*:1]c1nc2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2[nH]1`
- neutral M-state branch CRU:
  `[*:1]c1n([*:3])c2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2n1`
- retained p-DBX-derived bridge: `[*:1]Cc1ccc(C[*:2])cc1`
- complete product charge: `0`
- counterions: none
- retained physical chain caps: `H` and `H`

The linker string is the retained product bridge, not the dibromide reactant.
The two leaving Br atoms and the two H atoms removed when a complete bridge
forms are treated as released HBr and are absent from the retained MD system.

The ordinary CRU has two benzimidazole rings. The current residue-replacement
contract exposes one selected N-H-derived branch position per CRU, so one CRU
can accept at most one DBX endpoint. The 10-chain, DP150, 120-bridge target
uses 240 of 1500 eligible CUs and therefore satisfies this restricted capacity.
It does not represent two simultaneous M-state substitutions in one CRU.

The mapped strings above are graph-validated CrossParGen inputs derived from
the supplied reaction drawing. They remain a software benchmark until the
generated RESP models, LigParGen-full force field, topology probes, and
portable-package validation all pass.

## Execution

Run `scripts/benchmarks/submit_a32_pbi_pdbx_m_state_nohup.sh` to launch the
force-field and immutable-package workflow. The default output archive is:

`xpoly_tier1_forcefield_packages/A32_PBI_PDBX_M_STATE/A32_M_PBI_PDBX_LIGPARGEN_RESP.cpgpkg`

This first script does not construct a membrane. Membrane construction should
only be added after the package passes all chemistry, RESP, force-field, and
topology gates.

The branch mapping preserves the atom identities in the supplied mechanism:
the DBX endpoint bonds to the imine-like N3, while N1 loses its hydrogen during
the transition to the neutral M state. It is not represented as direct
substitution on the original N1-H atom.

The corrected N3-mapped intermediates are isolated in
`chemistry_work_m_state_n3_v2`. A `chemistry_work_m_state_v1` directory from an
earlier script is stale evidence and must not be reused for this contract.
