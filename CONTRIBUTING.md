# Contributing to CrossParGen

Contributions should preserve CrossParGen's fail-closed parameter provenance,
topology coverage, and geometry audit behavior.

## Development checks

Create or activate a supported development environment, then run:

```bash
python -m pip install --no-build-isolation -e .
python -m pytest -q
crosspargen doctor --profile core --strict
```

Add focused tests for behavioral changes. Do not weaken a coverage or quality
gate merely to make a new chemistry pass; document and implement the required
parameter source or an explicit experimental fallback.

GitHub Actions runs **CrossParGen CPU checks** on pushes and pull requests
targeting `main`. It builds and installs a wheel, checks the CLI outside the
checkout, and runs the Python suite without requiring a GPU, cluster
software, or licensed reference fixtures. Tests for missing external tools
or authorized fixtures may be skipped; unexpected failures fail the job.
After a successful Actions run, repository administrators can make
**CrossParGen CPU checks** a required status check for `main` using branch
protection. The workflow file alone does not enforce that requirement.

## Files that must not be committed

Do not commit:

- BOSS or ORCA executables, databases, installation archives, or licensed
  documentation;
- generated BOSS/LigParGen numerical reference outputs unless redistribution
  permission is established;
- production trajectories, large run directories, Conda environments, or
  relocatable environment bundles;
- credentials, access tokens, private keys, personal cluster paths, or
  unpublished third-party data.

Authorized local numerical fixtures can be supplied to the test suite without
adding them to Git:

```bash
export CROSSPARGEN_BOSS_REFERENCE_DIR=/authorized/path/to/boss_reference
export CROSSPARGEN_LIGPARGEN_REFERENCE_DIR=/authorized/path/to/ligpargen_reference
python -m pytest -q
```

## Licensing

By submitting a contribution, you represent that you have the right to submit
it and agree that it will be distributed under Apache-2.0. Preserve upstream
copyright and license notices for adapted third-party material, and update
`THIRD_PARTY_NOTICES.md` when required.
