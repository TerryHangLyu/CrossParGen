# Source snapshot

This staging tree was created on 2026-09-24 from:

```text
xpoly_mainline_20260921
```

Included:

- `crosspargen/`: Python package and packaged parameter/template data;
- `tests/`: unit and workflow regression tests;
- `scripts/`, `tools/`, and `configs/`;
- environment YAML files and installation documentation;
- compact Direct BOSS experiment code, reports, and molecular input files.

Intentionally excluded:

- `runs/` and all production simulation outputs;
- `dist/` and relocatable Conda bundles;
- `.pytest_cache/`, bytecode, logs, and local doctor/bootstrap reports;
- the 39 MB historical baseline bundle and 118 MB raw Direct BOSS experiment
  outputs, neither of which is required by the package or test suite.
- BOSS/LigParGen-generated numerical regression fixtures. The public tests
  skip four external-data regressions unless `CROSSPARGEN_BOSS_REFERENCE_DIR` and
  `CROSSPARGEN_LIGPARGEN_REFERENCE_DIR` point to authorized local copies.

Validation in the source environment:

```text
PYTHONNOUSERSITE=1 python -m pytest -q
430 passed, 4 skipped
```

Packaging validation completed in a temporary directory:

```text
crosspargen-0.3.0.dev0-py3-none-any.whl
wheel installation: PASS
installed CLI startup: PASS
strict core doctor: PASS (failures=0, warnings=0)
```

The preparation scan found no personal absolute paths, private-key markers,
credential patterns, or files larger than 10 MB in this staging tree. Generic
example paths such as `/scratch/$USER` and `/store/users/$USER` remain in the
portable Slurm documentation by design.

This directory is a GitHub preparation area, not yet a public release. Review
`GITHUB_RELEASE_CHECKLIST.md` before publishing.
