# xpoly Mainline Migration: 2026-08-28

## Purpose

`xpoly_mainline_20260828/` is the active development tree for hardening xpoly
after the first successful external-terminal 181 adipate dry-2D membrane run.
It derives from `xpoly_mainline_20260718/`, which remains unchanged as the
validated research baseline.

The new tree contains source code, tests, scripts, configuration, documentation,
and the existing frozen baseline evidence. It intentionally does not copy the
large historical `runs/` directory, Python caches, editable-install metadata, or
new runtime output. New calculations must write to a user-selected run directory
outside the source tree or to the ignored local `runs/` directory.

## Regression Sources

- Source baseline: `../xpoly_mainline_20260718/`
- Successful external 181 adipate run:
  `../run_xpoly/181_adipate_b3lyp_v2_dry2d_scopefix_20260828/`
- Selected final structure:
  `../run_xpoly/181_adipate_b3lyp_v2_dry2d_scopefix_20260828/package/make_membrane_crosslinked/selected_dry_crosslinked_membrane.gro`

Do not modify these paths while developing the new mainline. Tests may read them
as external regression evidence but must write to temporary or new run paths.

## Hardening Priorities

1. Unify environment, executable, and Python entry-point resolution. Add an
   `xpoly doctor` command that reports source path, package version, Python,
   RDKit, Foyer, ORCA, GROMACS, LAMMPS, MPI, and InterMol provenance.
2. Enforce the production order `atom typing -> bonded parameter coverage and
   provenance -> ORCA/RESP -> RTP/topology -> structure build`.
3. Add input fingerprints, output hashes, atomic stage manifests, and explicit
   `rebuilt`, `reused`, and `stale` states.
4. Remove runtime imports and subprocess calls into historical workflow folders
   and eliminate hard-coded external Python interpreters. Preserve old folders
   only as regression references.
5. Package final structures with all force-field dependencies through relative
   includes and verify them using `grompp` from a clean copied directory.

Only after these correctness and portability tasks should the project optimize
duplicate selector work, progress reporting, CPU/MPI utilization, and broader
physical validation.

## Version Identity

This development tree starts at package version `0.2.0.dev0`. External runs
must record both `xpoly_mainline.__version__` and the absolute imported module
path so an installed console script cannot silently use a different source tree.
