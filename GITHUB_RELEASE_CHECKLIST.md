# GitHub release checklist

- [x] Add the standard Apache License 2.0 for CrossParGen itself.
- [ ] Confirm with Wuhan University and all contributors that the software may
      be publicly released under Apache-2.0.
- [x] Move dated migration, handoff, and validation documents under
      `docs/history/` with an explicit historical-snapshot notice.
- [x] Add author and citation information.
- [x] Document the public GitHub issue tracker as the support and licensing
      contact channel.
- [x] Preserve the upstream MIT license and pinned source record for bundled
      CL&P-derived data.
- [x] Preserve the LigParGen MIT notice and identify PolyConf and other
      separately installed dependencies in `THIRD_PARTY_NOTICES.md`.
- [x] Keep BOSS and ORCA as external dependencies; no licensed executable or
      BOSS parameter database is present in this staging tree.
- [x] Remove BOSS/LigParGen-generated numerical regression fixtures from the
      public tree; retain opt-in environment variables for authorized copies.
- [x] Verify the public documentation against the current official BOSS page:
      BOSS remains external, is described only as free for academic use, and
      no BOSS executable or parameter database is redistributed.
- [x] Run a secret scan and review every detected absolute path.
- [x] Build an sdist and wheel from a clean source tree.
- [x] Install the wheel into an isolated target and run the strict core doctor
      profile (`failures=0`, `warnings=0`).
- [x] Install the wheel into a clean temporary target and start its CLI.
- [x] Run the public test profile after restricted-fixture separation and the
      CrossParGen compatibility migration (`430 passed, 4 skipped`).
- [x] Exclude large validation datasets from the first source release; reserve
      DOI-backed archival publication for a later validated dataset release.
- [ ] Initialize Git only after the staged file list is reviewed.
