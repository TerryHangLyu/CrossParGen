# A31-derived benchmark: S-S-B comb PEI--EGDE

## Model scope

This benchmark is a deterministic, literature-directed surrogate for the
branched PEI--ethylene glycol diglycidyl ether system reported by Ding et al.
(*Chemosphere* 2020, DOI `10.1016/j.chemosphere.2019.125122`). The article
supports branched PEI and EGDE epoxide opening, but it does not define a unique
commercial-PEI molecular graph. This model must therefore not be described as
an exact reconstruction of that feed polymer.

The prepolymer uses 38 complete `S-S-B` repeats per chain:

- `S = [*:1]NCC[*:2]`
- `B = [*:1]N(CCN)CC[*:2]`
- reacted `B = [*:1]N(CCN[*:3])CC[*:2]`
- opened EGDE bridge = `[*:1]CC(O)COCCOCC(O)C[*:2]`

This is 114 CrossParGen CU slots but 152 ethyleneimine-derived N units per
chain. Only the primary amine on each `B` unit is eligible in this first
reaction-state benchmark. Ten chains provide 380 eligible endpoints; 120 EGDE
bridges consume 240 of them. The dry reference state is neutral and needs no
counterions.

This distinction is itself part of the benchmark contract. One chemical CRU is
the ordered composite `S-S-B`, whereas CrossParGen represents it with three CU
slots. Moreover, that composite contains four ethyleneimine-derived N units
because `B` contains both a backbone tertiary N and a pendant primary N. Thus,
per chain:

```text
38 chemical S-S-B CRUs
= 114 CrossParGen CUs
= 152 ethyleneimine-derived N units
```

A valid implementation must preserve all three counts independently. It must
not interpret `cus_per_chain=114` as either 114 chemical `S-S-B` repeats or an
ethyleneimine DP of 114. A31 therefore provides an explicit regression case in
which the chemical CRU is not identical to the builder's CU.

## Nohup workflow

From the CrossParGen repository root, submit the sequential force-field and
10 nm dry2d workflow with:

```bash
bash scripts/benchmarks/submit_a31_pei_egde_nohup.sh
```

The submitter starts
`run_a31_pei_egde_forcefield_and_dry2d.sh`, which first builds and validates:

```text
../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB/
  A31_PEI_EGDE_SSB_LIGPARGEN_RESP.cpgpkg
```

Only after package validation succeeds does it run the complete 10 nm dry2d
workflow under:

```text
../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB/dry2d_10nm/run/
```

Monitor the task with:

```bash
tail -f ../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB/\
a31_forcefield_and_dry2d.nohup.log

cat ../xpoly_tier1_forcefield_packages/A31_PEI_EGDE_SSB/\
a31_forcefield_and_dry2d.status
```

Submitting while the recorded PID is alive is rejected. If the force-field
package already exists, it must pass `package-validate` before reuse. The
dry2d worker keeps a stable run directory so a later invocation can use
CrossParGen's audited automatic resume logic.
