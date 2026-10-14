# Remaining Tier 1 serial benchmark runner

After A03 completed, the remaining Tier 1 cases are executed in the fixed order
below. Only one force-field or membrane workload is active at a time:

1. A10-derived pure-PVA--HDI surrogate;
2. A32-derived neutral single-M-state m-PBI--p-DBX surrogate;
3. A31-derived S-S-B comb-PEI--EGDE surrogate;
4. A44-derived F3 hydroxymethyl-PBD--IPDI surrogate.

Each case first builds or validates its immutable `.cpgpkg`, then runs or
resumes its 10 nm `dry2d-build`. A failure stops the serial runner at that case.
Repeating the same command validates and reuses completed packages and lets the
normal CrossParGen resume planner continue existing run directories.

Submit the complete sequence from the repository root with:

```bash
bash scripts/benchmarks/submit_t1_remaining_forcefield_and_dry2d_nohup.sh
```

Monitor it with:

```bash
tail -f ../xpoly_tier1_forcefield_packages/T1_REMAINING_SERIAL/\
t1_remaining_serial.nohup.log

cat ../xpoly_tier1_forcefield_packages/T1_REMAINING_SERIAL/\
t1_remaining_serial.status
```

The ordered completion table is written to
`T1_REMAINING_SERIAL/t1_remaining_serial.tsv`. Individual case directories keep
their own force-field, dry2d, provenance, and completion audits. The A10, A31,
A32, and A44 models remain evidence-scoped surrogates as documented in their
case-specific benchmark notes; serial execution does not change those chemistry
contracts.
