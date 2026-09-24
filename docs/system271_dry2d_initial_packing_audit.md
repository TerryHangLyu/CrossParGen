# system271 dry2d initial-packing audit

Date: 2026-09-25

## Conclusion

The system271 dry2d stall was caused by a build-specific 15.12 nm bulk box
being stored in the portable single-chain `source.json` and later inherited as
a dry2d x/y default. It was not caused by DP confusion: the source chain has
150 residues and 2837 atoms.

The 15.12 nm value came from an explicit historical command:

```text
bulk3d-build ...
  --chains 20
  --cus-per-chain 150
  --crosslinks 240
  --box-nm 15.12 15.12 15.12
```

The preserved command and target contract are in:

```text
pyridine_181_271_361_ligpargen_resp_forcefields_20260922/
  system271/bulk3d_20chains_dp150_xlinks240_box15p12nm/target_system.json
```

## Provenance chain

1. `dry2d-build`/`bulk3d-build` parsed `--box-nm` into the target contract.
2. `run_one_system()` passed this box to
   `build_uncrosslinked_dry_membrane()`.
3. The first chain materialization passed that build box to
   `materialize_uncrosslinked_chain_source()`.
4. Legacy `source.json` stored it as top-level `box_nm` without provenance.
5. `_copy_required_package()` and portable-package export copied that file
   unchanged.
6. A later dry2d build used source x/y and replaced only z, producing
   `15.12 x 15.12 x 10.0 nm` for 10 DP150 chains.

Thus the old field mixed two different concepts: a temporary/source-producing
build box and a reusable chemistry-package default. It must not be inherited
when chain count, geometry mode, or film thickness changes.

## Cross-system values

The values observed in old transfer packages are historical build context:

| System | Legacy source box (nm) | Origin |
| --- | --- | --- |
| 091 | 30.65368 cubed | explicit later bulk3d build |
| 181 | 34.643224 x 34.643224 x 12 | older chain-build default/context |
| 271 | 15.12 cubed | explicit early bulk3d build |
| 361 | 30.65368 cubed | explicit later bulk3d build |

They are not chemistry-specific recommended boxes.

## Corrected behavior

- New chain-source contracts use schema
  `crosspargen.uncrosslinked_chain_source/v2` and identify themselves as
  portable single-chain geometry.
- Build-specific box and random-packing values are no longer top-level build
  defaults in newly materialized sources.
- Export migrates legacy values into provenance with
  `usable_as_build_default=false`.
- dry2d ignores legacy source boxes. Without explicit `--box-nm`, it calculates
  x/y from the current atom count, usable z height, target initial atom density,
  and chain bounding diameter.
- `dry2d-build --box-nm X Y Z` permits an explicit override; Z must equal
  `--box-height-nm` when both are supplied.
- The resolved full box participates in the target fingerprint and completion
  cache matching.
- Completion reuse also requires the current initial-packing policy version,
  so pre-fix candidates cannot be silently reused after this algorithm change.
- A preflight audit rejects clearly infeasible high-density boxes before the
  rejection sampler starts.
- Packing uses a periodic `cKDTree` spatial index and reports chain number,
  trials, elapsed time, and cumulative acceptance rate.

For the reported system271 input (10 chains, DP150, 2837 atoms/chain, 10 nm
height), automatic resolution gives approximately:

```text
34.562 x 34.562 x 10.000 nm
effective initial atom density: 2.500 atoms/nm^3
```

The inherited `15.12 x 15.12 x 10.0 nm` alternative has an effective density
of 13.063 atoms/nm^3 after wall clearance and is rejected during preflight.

A real fixed-seed packing replay with the corrected box placed all 10 chains
in 431 total trials. The per-chain trial counts were
`1, 3, 13, 5, 45, 41, 57, 24, 102, 140`; the complete packing and geometric
audit finished in about 6 seconds on the local CPU.

## Reproducibility

The random seed remains fixed by default. Reproducibility now means repeating
the same declared build contract; a stale box from an unrelated build is not
part of that contract. Preflight and packing audits record the resolved box,
its provenance, density estimates, and trial statistics.
