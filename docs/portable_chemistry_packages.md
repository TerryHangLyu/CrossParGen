# Portable Chemistry Packages (`.cpgpkg`)

CrossParGen separates expensive chemistry parameterization from repeatable
model construction:

```text
chemical input
  -> atom typing / bonded and LJ assignment / RESP
  -> bonded coverage and PolyConf pdb2gmx/grompp probe
  -> immutable .cpgpkg
  -> any number of dry2d or bulk3d builds
```

## What is frozen

A `.cpgpkg` is a single ZIP-compatible archive with a CrossParGen-specific
extension. It contains a `manifest.json` and a `payload/` tree. The manifest
records the schema, CrossParGen version, chemistry identity, backend, active
force-field directory, and the size and SHA256 digest of every payload file.
The package ID is derived from this content. Build commands validate every
entry before extraction and reject missing, extra, duplicated, unsafe, or
modified members.

The payload contains the normalized chemical graph, residue-state plan, RESP
charges and projection evidence, atom-typing/parameter provenance, generated
GROMACS force field, PolyConf templates or the minimum geometry evidence needed
to regenerate them, and accepted gate audits. QM wavefunctions, trajectories,
Conda environments, BOSS, and LigParGen executables are not included.

The force-field directory is system-qualified, for example:

```text
generated_forcefield/PYRIDINE_181_LIGPARGEN_FULL.ff
```

BOSS or LigParGen is needed during LigParGen-full parameterization, but not on
a machine that only consumes the finished `.cpgpkg`. GROMACS, LAMMPS, PolyConf,
and the normal CrossParGen runtime remain required for model construction.

## Automatic export

`copolymer-input --auto-resp` now performs the final PolyConf chain,
`pdb2gmx`, and `grompp` probe and writes a system-qualified `.cpgpkg` after all
gates pass. Failure of the final probe blocks export. Use
`--portable-package-out /path/name.cpgpkg` to choose the destination.
`--no-portable-package` is a diagnostic escape hatch and is not recommended
for production parameterization.

An existing completed package can be frozen explicitly:

```bash
crosspargen package-export \
  --package-dir ./runs/system181/package \
  --out ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg

crosspargen package-validate \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg
```

## Repeated 2D and 3D construction

The same archive can be copied to another compatible CrossParGen installation
and used repeatedly. The archive is never modified. Each run validates and
extracts it into a content-addressed directory below its run directory, then
stages a writable working package.

```bash
crosspargen dry2d-build \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg \
  --run-dir ./runs/181_dry2d \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --box-height-nm 10 \
  --candidate-count 2 \
  --min-successful-candidates 1 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing

crosspargen bulk3d-build \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg \
  --run-dir ./runs/181_bulk3d \
  --chains 20 \
  --cus-per-chain 150 \
  --crosslinks 240 \
  --box-nm 30.654 30.654 30.654 \
  --candidate-count 1 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing
```

`--package-dir` remains supported for legacy mutable chemistry directories.
Exactly one of `--package-dir` and `--chemistry-package` must be supplied.
Target chain count, degree of polymerization, crosslink count, and box geometry
are build inputs rather than immutable chemistry identity. If a different
degree of polymerization is requested, CrossParGen regenerates the PolyConf
chain in the writable run copy while preserving the archived force field and
chemistry.

## Regression references

The 091, 181, 271, and 361 pyridine LigParGen-full + RESP transfer packages
are the initial reference set. Their normalized chemistry, RESP charge table,
RTP, nonbonded, and bonded SHA256 values plus model/template counts are frozen
in `configs/cpgpkg_pyridine_series_regression.json`. Tests compare installed
reference packages against those answers when the external packages are
available; the large source packages are intentionally not stored in Git.
