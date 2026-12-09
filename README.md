# CrossParGen

**CrossParGen** (*Crosslinked Polymer Parameter Generator*) is an auditable
workflow for force-field parameterization and all-atom model construction for
ordinary, block, and crosslinked polymers. It supports explicit LigParGen/BOSS
or GROMACS OPLS parameter paths, constrained RESP charges, and 2D membrane or
periodic 3D bulk construction with topology and geometry gates.

The project was developed under the working name `xpoly`. The public command
and Python namespace are now `crosspargen`. The legacy `xpoly-mainline`
command, `xpoly_mainline` namespace, and `XPOLY_*` environment variables are
accepted as compatibility interfaces but are deprecated for new workflows.

Lead developer: **吕行**, Postdoctoral Researcher, Professor Bing Huang's
Research Group, College of Chemistry and Molecular Sciences, Wuhan University.
Citation metadata are provided in `CITATION.cff`.

## License and external dependencies

CrossParGen is open-source software distributed under the Apache License 2.0.
The license permits academic and commercial use, modification, and
redistribution of CrossParGen itself under its stated conditions. See
`LICENSE` for the exact terms.

External programs and data retain their own terms. In particular, CrossParGen
does not redistribute BOSS executables or parameter databases. Users of
LigParGen/BOSS or the experimental direct-BOSS backend must obtain BOSS from
its developers and comply with the applicable BOSS terms. The BOSS developers
currently describe BOSS 5.1 as free for academic use; CrossParGen does not
grant or verify BOSS usage rights for academic, commercial, or other users.
Third-party attributions are collected in `THIRD_PARTY_NOTICES.md`.
Contribution and restricted-file rules are documented in `CONTRIBUTING.md`.

This repository snapshot contains the source, tests, installation scripts,
environment definitions, and compact documentation. Large simulation runs,
Conda environments, and historical validation trajectories are intentionally
kept outside the source repository.

## NVIDIA GPU Installation

The host administrator installs the NVIDIA kernel driver and, when GROMACS is
not already available, a compatible CUDA Toolkit. CrossParGen does not install or
modify either component. The default installer applies this ordered policy:

1. Reuse a local or module-provided CUDA/thread-MPI GROMACS 2024.x build.
2. Otherwise, find a host CUDA Toolkit and build GROMACS 2024.5 with CUDA,
   OpenMP, and thread-MPI into the CrossParGen Conda environment.
3. If neither is available, stop with an auditable blocker and ask the user or
   administrator to install/load CUDA. It does not silently download a Conda
   CUDA Toolkit.

Run the automated host-tools-first installation from this directory:

```bash
bash scripts/install_crosspargen_host_gpu.sh
conda activate crosspargen-gpu
```

This one installer creates or updates three managed environments: `crosspargen-gpu`
for CrossParGen and GROMACS, and the dependency-isolated `crosspargen-lammps` sidecar for
CUDA LAMMPS and its matching OpenMPI, plus `crosspargen-qm` for xTB,
GPU4PySCF, and the PySCF CPU fallback. Only `crosspargen-gpu` is activated by the
user; CrossParGen resolves both sidecars automatically. Set
`CROSSPARGEN_SKIP_LAMMPS=1` only for a typing/QM-only installation. A CPU LAMMPS
sidecar can be selected with
`CROSSPARGEN_LAMMPS_ENV_FILE=environment-lammps-cpu.yml`.

The dry builder uses the `polyconf` subproject from OMaraLab PolyConstruct,
not the unrelated `polyconf` 0.1/0.2 package on PyPI. The environment files
pin the validated PolyConstruct source commit and install its runtime
dependencies through Conda before pip installs that subproject.

Set `CROSSPARGEN_GROMACS_MODULE` or `CROSSPARGEN_CUDA_MODULE` before running the script when
a site requires a fully qualified module name. The installer records its
decision in `crosspargen_gromacs_bootstrap.json`. A module GROMACS is loaded only in
the `gmx` child process, preventing a module-provided Python stack from
replacing the active Conda Python. If source compilation is needed, only the
official 40 MB GROMACS 2024.5 source archive is downloaded; its SHA256 is
verified before use.

After installation, validate the managed QM fallback stack and both MD engines
with
`crosspargen doctor --profile auto-dry2d --require-managed-env-tools --strict`.
When the installer deliberately reuses a qualified site GROMACS installation
(`strategy=reuse_system_gromacs`), it automatically adds and prints
`--allow-system-gmx`. This exception applies only to the already-probed GROMACS
executable; the LAMMPS, MPI, and QM sidecars remain strictly checked.
GPU4PySCF availability is reported separately; its absence activates the
audited PySCF CPU fallback rather than invalidating the installation.

The geometry-cleanup compatibility runtime is distributed in the repository
and wheel under `pe_cc_smoke/`; it is not an external sibling-directory
requirement. The `dry2d`, `gpu-dry2d`, `auto-dry2d`, and `full` doctor profiles
validate this bundled runtime as `cleanup_runtime`. A missing
`lammps_soft_relax.py` or any other required cleanup component therefore makes
installation validation fail before a membrane run starts.

The validated two-dimensional crosslink-site selector is also bundled as
`crosspargen/pinned_v5_selector.py`. Its SHA256 is checked before every use,
and the same doctor profiles report it as `selector_runtime`. A clean clone no
longer needs a sibling `Algorithms_for_building_2D_membrane` directory.

`dry2d-build` automatically resolves `gmx` from the active environment and
`lmp`/`mpiexec` from the managed `crosspargen-lammps` sidecar. Its default
`--lammps-acceleration auto` mode selects `soft/gpu`, `soft/kk`, or CPU from
the executable's reported capabilities and the externally assigned
`CUDA_VISIBLE_DEVICES`. Production preflight never invokes `nvidia-smi`.
GPU execution additionally requires `--lammps-gpu-architecture` (or
`CROSSPARGEN_GPU_ARCH`) and a matching native cubin found by static
`cuobjdump` inspection. Explicit
`--lammps-acceleration cpu|gpu|kokkos`, `--gmx-command`, `--lammps-command`,
and `--mpiexec-command` remain available as expert overrides. See
`docs/install_gpu_nvidia.md` for the dependency boundary and verification
details.

Build CPU resources are explicit and independent: `--gromacs-ntomp N` applies
`-ntmpi 1 -ntomp N` to every GROMACS relaxation, cleanup, formal annealing,
adaptive annealing, resume, and fallback stage. `--lammps-cpu-ranks N`
controls one-rank-per-core CPU LAMMPS, `--lammps-gpu-ranks N` controls GPU MPI
ranks (normally one per visible GPU), and `--lammps-kokkos-threads N` controls
host OpenMP threads per Kokkos rank. The legacy `--lammps-ranks` spelling is
an alias for CPU ranks only. Explicit CPU mode may use an MPI LAMMPS executable
that is dynamically linked to CUDA, but launches it without accelerator flags
and with stage-local CUDA/Open MPI/UCX isolation. `auto` mode does not silently
choose that linked CPU path: use `--lammps-acceleration cpu` deliberately, or
provide a genuinely CPU-only executable with `--lammps-cpu-command`. The
historical `--annealing-ntomp` spelling remains an alias for
`--gromacs-ntomp`; conflicting values are rejected. Requests larger than the
current taskset/cpuset's distinct physical-core allocation fail before MD.
Each build writes `runtime_resources.json` with requested/effective settings,
the parent CPU set, executed MD commands, and LAMMPS rank-affinity evidence.

CPU LAMMPS stages use one MPI rank per selected physical core. CrossParGen
derives the eligible CPUs from the current process affinity (or the optional
`CROSSPARGEN_CPU_IDS`/`CPU_CORES` reservation), removes inherited OpenMP
placement variables only from the LAMMPS child environment, and verifies each
live rank before allowing the soft-potential stage to continue. This common
implementation covers formal dry2d cleanup, bulk3d cleanup, pushring, pushout,
and candidate-repair soft runs. Formal cleanup writes
`lammps_rank_affinity_audit.json`; reusable cleanup runs write a prefix-specific
`*_mpi_affinity_audit.json` without overwriting earlier attempts. A collapsed
or out-of-reservation rank layout fails immediately instead of silently running
on one CPU. For a single-node Slurm allocation expressed as one task with
multiple CPUs per task, CrossParGen declares exactly the validated local core
count as Open MPI host slots before launching ranks. Open MPI's Slurm RAS
component reports task slots rather than CPUs per task, so it is excluded for
this validated single-node launch. This is not oversubscription: the explicit
slot contract is emitted only after the current cpuset has been shown to contain
enough distinct physical cores, and the rank wrapper still confines every
process to that cpuset.

Once a GPU or Kokkos LAMMPS process has started, a nonzero return code is a
hard failure. CrossParGen never starts an immediate CPU retry in the same run;
recovery requires a fresh explicit CPU submission. This prevents a group of
concurrent jobs from re-entering a possibly unhealthy NVIDIA driver through
CUDA-aware MPI immediately after accelerator initialization failures.

`environment-gpu-nvidia.yml` remains an explicit expert-operated portable
profile for exceptional hosts, but it is no longer an automatic fallback.
`environment-gpu-nvidia-latest.yml` remains the larger opt-in 2026.3 profile.

## Development Installation

From the repository root, install this source tree without PEP 517 build
isolation when the host cannot reach PyPI reliably:

```bash
conda activate crosspargen-gpu
python -m pip install --no-build-isolation -e .
crosspargen doctor --profile core --strict
```

For a new CPU-oriented Python environment, use `environment.yml`. ORCA remains
an optional externally licensed backend rather than the automatic default.
BOSS 5.1 is also a separately licensed external dependency: it is not
redistributed by CrossParGen. Its developers currently describe it as free for
academic use. Users who select a LigParGen-full or direct-BOSS
parameterization path must obtain BOSS from its developers under the terms
applicable to their institution and intended use, and set `BOSSdir` to their
local installation. Commercial and other non-academic or borderline uses
must be confirmed with the BOSS rights holder; CrossParGen does not make that
eligibility decision. Missing BOSS files stop those backends with an explicit
diagnostic; CrossParGen does not silently substitute a different parameter source.
External tools are checked by the `dry2d`,
`gpu-dry2d`, `resp`, or `full` doctor profiles; they are not silently assumed
to exist just because the Python package installed successfully.

This directory is intentionally separate from the dated reference workflows.
The dated folders are treated as regression evidence and implementation
references, not as the production codebase.

## Offline Slurm deployment

An installed three-environment CrossParGen stack can be moved to a compatible Slurm
server without reinstalling Conda packages or using network access:

```bash
crosspargen slurm-bundle --out ./dist/crosspargen-slurm-bundle.tar
```

The generated archive includes server installation, activation, compute-node
doctor, `sbatch`, and graceful-cancellation templates. Each batch job uses one
transactional private-workspace lifecycle: the wrapper selects a site-appropriate
temporary root, stages the bundle, unpacked runtime, and scientific work there,
then synchronizes work back before cleanup on handled exits. Users do not choose
between scratch and in-place modes. See
`docs/slurm_portable_bundle.md`. Licensed external tools such as BOSS and ORCA
are not redistributed by this command.

## Design Contract

The mainline must preserve the behavior proven by `goal_20260713_1`:

1. Build raw crosslinked structures by replacing selected polymer fragments with
   a predefined post-crosslinking `monomer-crosslinker-monomer` product
   fragment.
2. Handle residue charge constraints explicitly, including neutral PS-DVB
   fragments and the known `+2` fragment in the 20260702 system.
3. Generate or install force-field residue/topology inputs, including `.rtp`,
   optional `.hdb`, `specbond.dat`, and `pdb2gmx` checks.
4. Run the latest strict cleanup loop:
   QC -> push pierced rings -> InterMol/LAMMPS soft -> GROMACS L-BFGS EM ->
   final QC -> guided retry when needed.
5. Emit JSON and CSV audit records for every major step.

## Historical Validation Evidence

Large reference workflows and production trajectories are not committed to
this source repository. Compact provenance and validation summaries are kept
in the documentation; external datasets should be published separately with
stable checksums or archival identifiers.

## One Parameterization, Repeated Builds

Successful `copolymer-input --auto-resp` runs now finish with a PolyConf
single-chain `pdb2gmx`/`grompp` probe and automatically freeze the accepted
chemistry as an immutable `.cpgpkg`. The archive contains a content-addressed
manifest and a system-qualified force-field directory such as
`PYRIDINE_181_LIGPARGEN_FULL.ff`. It carries the chemistry, RESP charges,
templates, force field, and provenance needed for construction, but not BOSS,
LigParGen, QM wavefunctions, trajectories, or Conda environments.

Validate once and use the same file for independent 2D and 3D builds:

```bash
crosspargen package-validate \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg

crosspargen dry2d-build \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg \
  --run-dir ./runs/181_dry2d \
  --chains 10 --cus-per-chain 150 --crosslinks 120 \
  --box-height-nm 10 --candidate-count 2 \
  --gromacs-ntomp 12 --lammps-cpu-ranks 12 \
  --lammps-gpu-ranks 1 --lammps-kokkos-threads 1 \
  --lammps-gpu-architecture sm_89 \
  --execute-topology --execute-cleanup --execute-formal-annealing

crosspargen bulk3d-build \
  --chemistry-package ./PYRIDINE_181_LIGPARGEN_RESP.cpgpkg \
  --run-dir ./runs/181_bulk3d \
  --chains 20 --cus-per-chain 150 --crosslinks 240 \
  --box-nm 30.654 30.654 30.654 --candidate-count 1 \
  --gromacs-ntomp 12 --lammps-cpu-ranks 12 \
  --lammps-gpu-ranks 1 --lammps-kokkos-threads 1 \
  --lammps-gpu-architecture sm_89 \
  --execute-topology --execute-cleanup --execute-formal-annealing
```

The legacy mutable `--package-dir` interface remains supported. See
`docs/portable_chemistry_packages.md` for the archive contract, explicit export
command, cross-machine boundary, and 091/181/271/361 regression references.

## Current Entry Points

Normalize PE CRU/crosslink chemical input and write auditable residue-state
planning files:

```bash
python -m crosspargen.cli chem-input \
  --name PE \
  --CRU "[*]CC[*]" \
  --crosslink-fragment "[*:2]CC([*:1])C([*:3])C[*:4]" \
  --out-dir runs/chemical_input_pe
```

For the PE CRU, the preferred explicit input is `[*:1]CC[*:2]`.  The shorthand
`[*]CC[*]` is accepted and normalized left-to-right to `[*:1]CC[*:2]`.

Attempt Foyer atom typing on the generated PE head-repeat-tail oligomer:

```bash
python -m crosspargen.cli chem-input \
  --name PE \
  --CRU "[*]CC[*]" \
  --crosslink-fragment "[*:2]CC([*:1])C([*:3])C[*:4]" \
  --run-foyer \
  --out-dir runs/chemical_input_pe_foyer
```

This writes `foyer_typing_audit.json` and `residue_atom_types.csv`.  These atom
types are an auditable typing result, not a complete production-ready force
field package.

## Built-In CL&P Ionic Types

CrossParGen includes a source-pinned CL&P extension for graph-verified ionic
environments that are absent from the Foyer OPLS-AA SMARTS definitions. The
current layer covers dialkylimidazolium, N-substituted pyridinium, and
alkylsulfonate groups. Pyridinium parameters come from CL&P III
([DOI 10.1021/jp063901o](https://doi.org/10.1021/jp063901o)); the official
Padua Group files, MIT license, repository commit, and SHA-256 values are
bundled under `crosspargen/data/clp_pyridinium/`.

Recognition is graph gated. A positively charged six-membered aromatic ring
with one N is mapped to the CL&P pyridinium layer; neutral pyridine remains on
native Foyer `opls_520`-`opls_526`, and five-membered imidazolium follows its
separate existing layer. A user does not need a historical pyridinium RTP
directory for atom typing.

CL&P stock charges are not copied into generated residues. Constrained CrossParGen
RESP charges remain authoritative, and no `0.8` charge scaling is enabled by
default. OPLS-AA/CL&P functional-form compatibility also does not waive the
covalent-junction gate: new bond, angle, proper, or improper environments
outside the exact CL&P source scope must retain explicit analogue or QM
provenance before production use.

## Ordered Multi-CU Copolymer Input

The generalized `copolymer-input` command accepts an ordered list of
constitutional units. `--branching-index` is zero-based and identifies the CU
replaced by the post-reaction three-port branching residue. It also accepts
the target membrane scale as one all-or-none group: `--chains`,
`--cus-per-chain`, and `--crosslinks`. These values are validated immediately
and stored in `target_system.json` for downstream commands:

```bash
python -m crosspargen.cli copolymer-input \
  --name COP3 \
  --CRU \
    "[*]C(c1ccccc1)C[*]" \
    "[*]CC[*]" \
    "[*]C(O)C[*]" \
  --branching-residue "[*]C[*]C[*]" \
  --branching-index 2 \
  --crosslinker "[*]OC(=O)c1ccc(cc1)C(=O)O[*]" \
  --CU-charge 0 0 0 \
  --starting-cap H \
  --resp-cap CH3 \
  --ending-cap H \
  --crosslinker-charge 0 \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 60 \
  --run-foyer \
  --out-dir runs/cop3_foyer
```

RESP caps may remain explicit user-controlled model inputs. CrossParGen accepts any
syntactically and chemically valid one-port cap and records its directional
comparison with the actual neighboring CU in
`directional_resp_cap_design_audit.json`. A cap that reproduces the neighbor's
attachment element, formal charge, hybridization, aromaticity, bond orders,
and heavy-atom first shell is recommended. Deliberately smaller caps such as
`[C[*]]` remain valid lower-cost truncations; their context mismatch is visible
in the audit but does not stop parameterization.

For `--force-field-backend ligpargen-full --ligpargen-charge-source resp`,
omitting `--resp-cap` enables automatic directional cap assignment. The same
behavior can be requested explicitly with `--auto-resp-cap`. CrossParGen derives the
smallest valid one-port subgraph that preserves the actual neighboring CU's
attachment-atom first shell. LigParGen/BOSS then types the complete polymer
neighborhood, and CrossParGen confirms that every attachment atom used by the cap
inference received a type before RESP is allowed to start. Explicit
`--resp-cap` values always take priority. If one CU side occurs beside multiple
chemically inequivalent first shells, automatic inference fails closed and asks
for directional user caps or distinct CU states.

For the normal automated route, add `--auto-resp`. A successful invocation
then executes the fail-closed sequence
`Foyer typing -> bonded coverage -> xTB preoptimization -> GPU4PySCF B3LYP Opt/Freq/ESP -> constrained RESP -> GROMACS force-field package`.
Before GPU execution, CrossParGen checks backend availability and estimated VRAM.
An unavailable GPU, insufficient free VRAM, or a failed GPU attempt triggers
an explicit PySCF CPU continuation from the latest geometry checkpoint. Set
`--qm-backend orca` to retain the historical ORCA-native route, or
`--qm-backend pyscf` to request CPU execution directly.
The generated force field and its audit are written inside the chemistry
package. The standalone stage commands remain available for recovery and
debugging, but users do not need to invoke
`copolymer-cu-state-gromacs-package` after a successful automatic RESP run.
`dry2d-build` inherits the stored chain count, DP, crosslink count, and film
height when they are omitted. It does not inherit x/y box lengths from the
portable single-chain source. By default those lengths are calculated for the
current build; `--box-nm X Y Z` provides an explicit dry2d override. An
explicit value that conflicts with the stored target contract is rejected
rather than silently changing the target system.

Charged product-state packages use `--counterion AUTO` by default: a positive
product selects `CL-`, while a negative product selects `NA+`. Users may
explicitly request `CL`, `BR`, or `NA`; a charge-sign mismatch fails before
parameterization. The models come from active BOSS 5.1 `oplsaa.par` records
401, 402, and 407. Species, charge, and exact neutralizing count are stored in
the normalized chemistry and target fingerprint, written to `ions.itp`, and
are therefore not interchangeable during resume or reuse.

For ordered block polymers, use indexed CRU groups plus one repeat count per
group. The CU metadata use the same index suffix, so shell parsing cannot
detach charges or directional RESP caps from their CRU:

```bash
crosspargen copolymer-input \
  --name BLOCK_EXAMPLE \
  --CRU0 '[*]CC[*]' '[*]CO[*]' \
  --CRU1 '[*]C(=O)OCCO[*]' \
  --CRU-repeat 9 12 \
  --CU-charge0 0 0 \
  --CU-charge1 0 \
  --resp-cap0 '[C[*]]' '[C[*]]' \
  --resp-cap1 '[CO[*],[*]C(=O)OC]' \
  --starting-cap H \
  --ending-cap H \
  --out-dir runs/block_example
```

Here the chain has `9 * 2 + 12 * 1 = 30` CUs. In indexed multiblock mode
`--cus-per-chain` is derived; supplying a different value is a hard error.
The package writes `polymer_architecture.json`,
`expanded_chain_sequence.csv`, `physical_cap_connection_audit.json`, and
`directional_resp_cap_design_audit.json`. Physical caps are retained chain
chemistry; directional RESP caps are artificial boundary models and are not
interchangeable with physical caps.

### Ordinary non-crosslinked polymers

`copolymer-input` also accepts an ordinary polymer without reaction chemistry.
Omit `--branching-residue`, `--branching-index`, and `--crosslinker` together.
The package then contains only START, NORMAL, and END CU states; no branch or
XLINK states, special-bond rules, crosslink RESP model, or counterion plan is
generated. For example:

```bash
crosspargen copolymer-input \
  --name PE \
  --CRU '[*]CC[*]' \
  --CU-charge 0 \
  --starting-cap H \
  --ending-cap H \
  --cus-per-chain 150 \
  --auto-resp \
  --out-dir runs/pe_dp150
```

With `--auto-resp`, this runs ordinary-neighborhood Foyer typing, bonded
coverage, QM/RESP, and GROMACS force-field packaging. If `--cus-per-chain` is
present, it then writes one audited PolyConf chain to
`uncrosslinked_chain_source/chain.pdb`. Without `--cus-per-chain`, it stops at
the force-field package. Ordinary mode accepts no nonzero `--crosslinks`.

Adding `--auto-dry2d` and a chain count builds an ordinary dry membrane. It
packs the requested number of PolyConf chains, builds the topology, runs the
generic overlap/bond/angle/piercing cleanup before formal dynamics, performs
the first dry-film `EM -> annealing -> post-EM` relaxation, reruns the ordinary
final cleanup gate, and then performs adaptive multi-cycle annealing until the
quenched potential energy saturates. The accepted result is written under
`make_membrane_uncrosslinked/`. Because no reaction chemistry was provided, it
explicitly skips the balanced selector, crosslinker/counterion insertion,
specbond reaction topology, post-reaction cleanup, and crosslinked-candidate
selection.

```bash
crosspargen copolymer-input \
  --name PE_DRY \
  --CRU '[*]CC[*]' \
  --CU-charge 0 \
  --starting-cap H \
  --resp-cap '[C[*]]' \
  --ending-cap H \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 0 \
  --auto-dry2d \
  --out-dir runs/pe_dry
```

`--box-height-nm` controls the initial z box height and therefore the
separation of the two z walls (default 12 nm). The relaxed xy dimensions and
the measured polymer thickness are outputs of relaxation and QC, not user
targets. Initial x/y packing lengths are calculated from the current chain
atom count, usable z height, and chain extent. A legacy `source.json` box from
another bulk3d or dry2d run is recorded for provenance but never reused as the
new packing default. Use `--box-nm X Y Z` only when an explicit initial x/y
cell is required. `crosspargen show-capabilities` prints the versioned support matrix;
`--out capability_matrix.json` also records it as JSON.

### Provisional LigParGen fallback for missing bonded terms

The default missing-parameter policy is `fail`. To explicitly permit a
LigParGen/BOSS fallback during the pre-RESP bonded-coverage gate, add:

```bash
--missing-parameter-policy ligpargen-provisional \
--ligpargen-command /path/to/ligpargen \
--ligpargen-bossdir /path/to/boss
```

The same options are accepted by `copolymer-cu-state-bonded-coverage` for a
standalone recovery run. CrossParGen builds H-capped local models around each
unresolved bond, angle, or proper torsion; completes intersecting rings,
conjugated/resonant regions, charged groups, and their coordination shell; and
then increases the chemical-graph bond-shell depth until it obtains at least
two distinct models per sampled chemical context. This depth counts traversed
bonds, not Cartesian distance. Duplicate atom sets are not counted as
independent evidence. Each model receives its explicit formal charge before
LigParGen execution. The term is accepted only when all overlap sizes and
sampled contexts return one identical parameter signature. CrossParGen also verifies
OPLS combination/1-4 conventions, maps the result back by molecular graph, and
reruns the original coverage gate. Ambiguous rows, unsupported impropers,
incompatible function forms, missing 1-4 pairs, and conflicting parameter
signatures remain hard blockers. Adaptive overlap models may contain up to 200
atoms with the current LigParGen CLI policy.

This mode never imports LigParGen atom types or CM1A charges. Foyer remains the
atom-typing source and constrained CrossParGen RESP remains mandatory. Installed
rows are labeled `ligpargen_provisional_parameter`; the generated package is
runnable but retains a non-production caveat until those terms are replaced
or validated by a suitable junction-specific QM parameterization. LigParGen
and licensed BOSS files are user-provided and are not downloaded by the CrossParGen
installer. `CROSSPARGEN_LIGPARGEN` and `BOSSdir` may replace the two explicit paths.

### Strict LigParGen full backend

`ligpargen-full` is a separate, opt-in force-field backend. Atom types, LJ
terms, baseline CM1A/CM1A-LBCC charges, bonds, angles, proper and improper
torsions, combination rule, and OPLS 1-4 scaling all come from overlapping
LigParGen/BOSS neighborhood calculations. Ordinary states use expanding CU
windows. Crosslinked states additionally sample the complete reacted
`CRU_start-branch_CRU_normal-CRU_end / XLINK /
CRU_start-branch_CRU_normal-CRU_end` neighborhood.

```bash
crosspargen copolymer-input \
  --name PVP_5CHAINS_DP121 \
  --CRU '[*]C(N1C(=O)CCC1)C[*]' \
  --CU-charge 0 \
  --starting-cap H \
  --ending-cap H \
  --chains 5 \
  --cus-per-chain 121 \
  --crosslinks 0 \
  --force-field-backend ligpargen-full \
  --ligpargen-charge-source resp \
  --auto-resp-cap \
  --auto-resp \
  --out-dir runs/pvp_5chains_dp121
```

The default `--ligpargen-charge-source resp` runs the established CrossParGen
constrained RESP calculation and replaces only the RTP charges. Atom types,
LJ terms, and every bonded parameter remain LigParGen/BOSS-derived. Select
`--ligpargen-charge-source cm1a-lbcc` for the all-LigParGen baseline; its raw
trimer charges are projected to START/NORMAL/END and each residue is closed to
its declared integer CU charge with a recorded uniform correction.
Automatic cap decisions and their post-typing confirmation are recorded in
`automatic_resp_cap_assignment_audit.json`; resolved cap SMILES are also stored
in `normalized_chemical_input.json`. Supplying `--resp-cap` instead preserves
the manual-cap workflow and skips this automatic confirmation stage.

Resume an existing chemical-input package with:

```bash
crosspargen copolymer-ligpargen-full-package \
  --package-dir runs/pvp_5chains_dp121 \
  --ligpargen-charge-model CM1A-LBCC
```

The source-isolation gate records that Foyer and stock GROMACS comparison data
were not consumed. Outputs are written to
`generated_forcefield/LIGPARGEN_FULL.ff` and
`ligpargen_full/ligpargen_full_audit.json`. The validated scope includes
ordinary single-CU, ordered multi-CU, ordered multiblock, and supported
two-ended residue-replacement/specbond crosslinked polymers. A coherent,
runnable force field does not by itself prove every novel torsion against QM
or experiment.

A crosslinked dry-film run uses the same chemistry input plus the reaction and
target-size fields:

```bash
crosspargen copolymer-input \
  --name PE_LIGPARGEN_XLINK \
  --CRU '[*]CC[*]' \
  --branching-residue '[*:1]C([*:3])C[*:2]' \
  --branching-index 0 \
  --crosslinker '[*:1]CC[*:2]' \
  --CU-charge 0 \
  --starting-cap H \
  --ending-cap H \
  --crosslinker-charge 0 \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --force-field-backend ligpargen-full \
  --ligpargen-charge-source resp \
  --auto-resp-cap \
  --auto-dry2d \
  --out-dir runs/pe_ligpargen_xlink
```

Before QM/RESP starts, every overlapping LigParGen assignment must pass its
atom/LJ and bonded consensus gates. After `pdb2gmx/specbond`, CrossParGen checks the
written topology against the numerical RTP and exact LigParGen special-bond
registry, including graph-derived 1-4 pairs. Missing or conflicting rows stop
the workflow; stock GROMACS bonded parameters are not silently substituted.

In this backend, every LigParGen bond, angle, proper, and improper occurrence
is projected onto its owning START/central-NORMAL/END residue and written with
explicit numerical parameters in `aminoacids.rtp`. Equivalent interactions
from the three NORMAL windows must have identical functions and coefficients;
the backend fails closed on any disagreement. Cross-residue interactions use RTP
`-ATOM` and `+ATOM` references. `ffbonded.itp` intentionally contains no
global lookup rows, so a coarse class such as `CT-CT` cannot silently select a
parameter from another residue context. Ordinary packages retain the validated
`all_dihedrals=0` behavior. Crosslinked packages use `all_dihedrals=1` so the
complete explicit cross-residue proper set survives `pdb2gmx` special-bond
processing. After `pdb2gmx`, the strict topology gate rejects every bonded
interaction without numerical parameters. It removes only a lookup-only proper
duplicate when the same atom quartet also has an explicit LigParGen RB row.
Special-bond interactions are materialized from exact LigParGen/BOSS rows. A
different pseudo-type may use the same bonded-class tuple only when every sampled
LigParGen row for that tuple has identical parameters; ambiguity fails closed.
The gate then expands the RTP and proves
numerical equality of every generated bond, angle, proper, and improper, and
checks that all generated 1-4 pairs are exactly the graph-distance-three set
required by LigParGen's `gen-pairs=yes`, `nrexcl=3` convention. This gate is recorded in
`ligpargen_full_explicit_topology_gate.json`.

### Experimental direct BOSS 5.1 backend

`boss-direct` uses the same strict overlap-consensus and explicit numerical RTP
export layer, but replaces the LigParGen runtime with direct calls to the
user-installed BOSS 5.1 toolchain:

```text
autozmat -> typeQLJ (QM charges? N) -> BOSS 711/FULLM -> strict source audit
```

Set `BOSSdir` or pass `--bossdir`. BOSS executables and databases are external,
licensed dependencies and are not bundled with CrossParGen. The backend requires
CrossParGen constrained RESP; BOSS zero charges are temporary placeholders and are
never accepted as production charges.

```bash
export BOSSdir=/path/to/boss

crosspargen copolymer-input \
  --name PE_BOSS_DIRECT \
  --CRU '[*]CC[*]' \
  --CU-charge 0 \
  --starting-cap H \
  --resp-cap '[C[*]]' \
  --ending-cap H \
  --force-field-backend boss-direct \
  --ligpargen-charge-source resp \
  --auto-resp \
  --out-dir runs/pe_boss_direct
```

The generated force field is `generated_forcefield/BOSS_DIRECT.ff`; detailed
parameterization evidence is stored under `boss_direct_full/`. A 242-atom
`C80H162` regression bypasses LigParGen's 200-atom boundary, and the PVP
H-capped trimer matches the LigParGen+BOSS reference numerically for atom/LJ,
bonds, angles, propers and impropers. The backend remains experimental and
fails closed for untraced, estimated or unsupported records. Current known
rejections include dimethyl carbonate, N-butylpyridinium and a duplicate-ID
ethylbenzene torsion case. See `BOSS_BACKEND_IMPLEMENTATION.md` for the exact
scope, commands, conversion rules and provenance.

Before charges are written to a LigParGen-full RTP, each residue state is also
quantized at GROMACS topology precision and closed to its declared integer
charge. Atoms that had equal input charges are corrected as one group. The
backend fails closed if charge closure cannot be achieved without breaking
that equality. For a crosslinked product, the two equivalent BRANCH states and
XLINK are closed jointly to the declared product charge; RESP does not replace
LigParGen atom/LJ or bonded parameters. Executed CU/state RESP tables are preserved when LigParGen
parameters are regenerated; temporary LigParGen compatibility charges cannot
be relabeled as RESP.

LigParGen-full builds overlapping chemical-environment fragments, completes
rings, conjugated/resonant groups, and charged groups, and grows each fragment
up to `--ligpargen-max-atoms` (default 200). A parameter is accepted only when
at least two distinct overlapping fragments give the same type and numerical
interaction. Missing overlap or disagreement fails closed. This route has a
fixed regression for the corrected-cap 9 x 16-CU plus 12-CU ordered multiblock
case (`starting_cap = OCCCCCCO[*]`): 38 fragments were accepted, the largest
contained 200 atoms, and the resulting 19-state RTP contains explicit numerical
bonds, angles, proper torsions, and impropers, including cross-residue terms.

For crosslinked dry2d construction, the balanced selector excludes the absolute
first and last CU of every chain because their START/END cap chemistry is not an
interior BRANCH state. Both linker endpoints must be written by `specbond.dat`.
The selector runs once per candidate; the all-atom builder reuses that plan only
after source, configuration, implementation, and output hashes pass provenance
validation. Stalled local topology refinement switches to hard-gate-validated
MILP instead of exhausting the full local iteration budget. The normal dry2d
resolution first tries the 10--50 A candidate window. If that graph cannot
satisfy the unchanged topology hard gates, CrossParGen automatically retries
with the complete cross-chain endpoint graph and zero distance weight. The
resolution audit records both solver attempts and the effective policy; this is
one workflow decision and does not require another user-selected mode. Bulk3d
retains its existing periodic three-dimensional selector. Dry2d counterions
are sampled with a conservative 0.25 nm z-placement margin after the covalent
network receives its final z centering. No later preparation step translates
the ion-containing structure. The temporary LAMMPS `wall/lj126` uses
`epsilon=1.0 kcal/mol`, `sigma=1.0 A`, and the purely repulsive cutoff
`2^(1/6)*sigma=1.122462 A`; these wall parameters are deliberately independent
of the ion-placement margin. A final preflight rejects counterion or
covalent-network atoms inside the 0.10 nm wall singularity guard and audits the
wall interaction layer without treating it as an excluded region. XLK placement
first removes selector candidate edges whose two attachment endpoints cannot
share any wall-safe direction, then performs a fixed-endpoint axial rotation
with a 1.5 A margin. The post-`pdb2gmx` XLK envelope is checked again before
counterion insertion. Bulk3d counterion sampling remains fully periodic.

Every dry2d GROMACS stage now uses the versioned
`crosspargen_gromacs_dry2d_wall_v1` contract. CrossParGen provisions
`crosspargen_wall_atomtypes.itp` after the force-field include and before the
first molecule type, then recursively verifies that `W` is defined exactly
once before both `grompp` and any expensive post-crosslink LAMMPS stage. The
GROMACS wall retains the established `W` parameters (`sigma=0.3190 nm`,
`epsilon=0.6500 kJ/mol`) and is distinct from the temporary LAMMPS WCA wall.
Legacy `xpoly_wall_atomtypes.itp` inputs are recognized and migrated, but are
not emitted by new runs. Adding this non-molecular overlay does not invalidate
an otherwise identical completed LAMMPS cleanup, so an old run directory can
resume at the final GROMACS EM boundary.

Rerun the same complete `dry2d-build` command to resume an interrupted build.

### Build status and release verification

`crosspargen status RUN_DIR` is a read-only JSON view of the last recorded
stage, last passed gate, failure reason, and whether the build holds the run
directory lock. It also reads existing completion audits from older builds.
For an older incomplete run or a copy detached from the running workspace, a
stage audit by itself does not prove that a job is alive. Query the directory
where CrossParGen is actually running, or use the scheduler to check liveness.

Selector failures distinguish an empty distance-window candidate graph
(`candidate_window_empty`), an infeasible solved model (`infeasible`), an
exhausted solver time limit (`solver_timeout`), and a proposed network rejected
by hard gates (`hard_gate_rejected`). A failed restricted search may report
`no_solution` without proving the full network impossible.

New crosslinked dry2d and bulk3d releases run an isolated `grompp` before
publication passes. `release_manifest.json` identifies the coordinates, all
topology dependencies, and `release_validation.mdp` by relative path and
SHA256. Verification uses the final energy-minimization MDP and does not run
dynamics. To independently check a
copied or older release using the matching MDP:

```bash
crosspargen validate-membrane-release --gro selected.gro --top topol.top --mdp release_validation.mdp
```
Before mutating scientific outputs or launching MD, CrossParGen writes
`resume_plan.json` and validates the target fingerprint, stage dependency
graph, artifacts, byte hashes, semantic MDP/topology hashes, QC results, and
available checkpoints. Completed first-dry and formal 11 ns stages are reused
from their validated terminal coordinates and do not require a checkpoint.
Incomplete compatible trajectories resume from their checkpoint. Formatting,
comments, and the legacy wall-overlay filename may be migrated when the
expanded physical model is unchanged; changes to the time step, schedule,
wall parameters, box, atom order, molecular topology, or target contract
invalidate the affected stage and its dependents. `--skip-first-relaxation`
remains a debugging/compatibility control and is not required for normal
production recovery.

The accepted resume plan is enforced by the executor. Legacy counterion
records that lack only newer lineage fields may be migrated without changing
coordinates when their output hashes, placement configuration, wall policy,
counts, and LAMMPS topology semantics still match. A completed formal LAMMPS
stage is not invalidated solely by a later change in MPI ranks, GPU id, or CPU
affinity. Legacy pre-EM coordinates from an unsuccessful outer cleanup remain
pending candidates until current bond, angle, piercing, wall, composition,
counterion, box, and connectivity checks pass. Local repair rounds are stored
under `geometry_repair/iteration_NNN`, allowing recovery from the last complete
round. Post-crosslink dry2d now follows a local-first policy: the historical
front-loaded 200,000-step LAMMPS soft-NPT cleanup is skipped, and checkpointed
10,000-step soft-NPT segments are used only after at most two outer
local-repair/original-force-field-GROMACS-EM attempts remain unsuccessful.
When the initial post-crosslink geometry is dirty, one bounded soft-potential
`xy` box/relax preconditioner may run first; z remains fixed and both walls are
retained. A failed original-force-field EM terminal is locally repaired before
it can seed the next soft-NPT segment, so the workflow neither discards the EM
response nor feeds an unsafe terminal directly into dynamics.
The two-attempt limit is an internal production policy rather than another
user-selectable workflow mode. It also suppresses legacy force/residual
fallback branches that could otherwise add an unreported third EM attempt.
When a later counterion/topology migration has changed the currently published
`conf.gro` bytes, a lineage-verified legacy pre-EM candidate may supersede only
the resulting `source_gro_byte_identical` failure. The plan records
`superseded_pending_validation`/`validate_downstream_checkpoint`; execution
then performs the full current QC without replaying the retired front-loaded
LAMMPS stage. A topology, atom-mapping, wall, box, or composition mismatch
rejects that downstream candidate and restarts from the earliest safe
local-first boundary.

The post-`pdb2gmx` topology is published as a complete, versioned bundle rather
than as a lone `topol.top`. CrossParGen recursively materializes local include
dependencies such as `posre.itp`, preserves nested relative paths, records each
file hash and the aggregate bundle hash, and repeats the closure check when a
cleanup workspace is staged. Includes inside conditional preprocessor blocks
remain part of the portable bundle. For a legacy run directory with a missing
published dependency, automatic resume can restore the closure only from the
probe topology named by the topology-gate audit and only when its recorded
SHA256 still matches. Otherwise the topology stage is marked stale and rebuilt;
the workflow never searches arbitrary directories for a same-named file.
Selected dry2d, adaptive-final-QC, and bulk3d outputs use the same closure
materializer. Managed absolute force-field includes are rewritten to portable
relative includes; an absolute dependency outside the declared package roots
is a hard error. Thus a selected output remains usable after the source run
directory is moved or removed.

Post-annealing dry-membrane uniformity QC is implemented inside the installed
`crosspargen.dry_membrane_uniformity_qc` module. The command-line wrapper no
longer imports `dry_membrane_qc_v5.py` from a sibling checkout or a user home
directory, so source, editable, and wheel installations use the same pinned
implementation. Its audit binds the implementation source hash, input GRO,
optional crosslink summary, configuration, and output TSV. The automatic
resume contract treats formal dynamics, formal post-EM, hard geometry QC, and
uniformity QC as separate evidence. If 11 ns dynamics and post-EM are valid but
uniformity QC is missing or stale, rerunning the complete command executes only
the post-annealing QC and acceptance steps; it does not invoke formal `mdrun`
again. `--uniformity-report-only` still records all finite metrics and a strict
uniformity result without turning threshold exceedance into a hard failure.
Grid CV and occupancy metrics are evaluated over periodic XY origin phases
after translation-covariant centering, so a pure wrapped XY translation cannot
change the reported pass/fail result. Chain center/orientation metrics exclude
crosslinker residues and use periodic XY centers. The implementation version is
part of QC provenance: upgrading this algorithm invalidates only uniformity and
selection evidence, not compatible formal dynamics or post-EM coordinates.

The post-`pdb2gmx` gate then requires zero missing parameters, exact RTP/topology
equivalence, exact graph-distance-three 1-4 coverage, and no stock GROMACS
bonded fallback before cleanup or annealing can begin.

Adding `--auto-dry2d` turns the same command into the end-to-end production
route and implies `--auto-resp`. After force-field packaging succeeds, CrossParGen
launches topology construction, structural cleanup, formal annealing, and the
adaptive quenched-energy saturation search. Its run directory defaults to
`<out-dir>_dry2d` and can be changed with `--dry2d-run-dir`. The complete
cross-stage record is `copolymer_end_to_end_pipeline_audit.json`; no dry2d work
is started if an earlier chemistry, parameter, or RESP gate fails.

Two-port CU and crosslinker strings are normalized left-to-right to port 1
(previous/head side) and port 2 (next/tail side). The shorthand branching
residue is normalized to `[*:1]C([*:2])C[*:3]`, where port 2 connects to the
crosslinker.

For three ordered CUs, the ordinary typing model contains three complete CRU
copies. The entire ordered `CU0-CU1-CU2` CRU is one GROMACS residue. The model
projects `CRU_START`, `CRU_NORMAL`, and `CRU_END`. The crosslinked typing model contains two
complete `H-CRU-CRU_BRANCH-CRU-H` chains joined through the crosslinker. For
the example above, each `CRU_BRANCH` is
`CU0-CU1-CU2_BRANCH`. The model projects the complete `CRU_BRANCH` and
`XLINK`; all other
CU instances provide realistic atom-typing context.

The stock Foyer OPLS-AA XML has nonbonded values but no SMARTS definitions for
its aryl-ester types. The command therefore writes a hashed, audited XML
overlay defining the existing `opls_471`, `opls_466`, and `opls_467` types. It
does not alter their force-field parameter values.

The command also writes four whole-CRU RESP models and ORCA inputs:
`cru_start_resp`, `cru_normal_resp`, `cru_end_resp`, and
`cru_branch_crosslink_resp`. Charge constraints exclude methyl RESP caps,
constrain the retained whole CRU to `sum(CU_charge)`, and constrain the
retained two-branch-plus-linker product to `crosslinker_charge`. Individual CU
sub-sums are diagnostic unless strict subconstraints are explicitly requested.

Newly generated RESP packages use a two-stage gas-phase B3LYP protocol. A
model with any atom-level formal negative center uses
`B3LYP/6-31+G(d,p) Opt Freq`; all other neutral/cationic models use
`B3LYP/6-31G(d,p) Opt Freq`. The optimized geometry then feeds a common
`B3LYP/6-311++G(d,p) RESP` single point. No SMD/CPCM model is added. Large
multi-CU packages use dedicated `CU0_START`, internal `CU_NORMAL`, and
`CUlast_END` models so physical terminal-cap charges come directly from RESP;
the inferred-terminal-H routine is available only through the explicit
`--allow-legacy-terminal-charge-completion` compatibility flag.

Current scope: graph construction, Foyer typing, bonded-parameter coverage,
RESP model generation and execution, constrained charge projection, and
production GROMACS force-field packaging are connected by the fail-closed
`copolymer-input --auto-resp` route. Full-chain packing, crosslinking,
structural cleanup, annealing, and final GROMACS validation remain downstream
`dry2d-build` stages so that the expensive membrane run has its own resumable
run directory.

### PMMA-EGDMA modest-crosslink smoke case

For EGDMA, the production fragment boundary is placed at each ester `O-CH2`
bond. This keeps each carbonyl-planarity improper entirely inside the branch
RTP residue:

```bash
python -m crosspargen.cli copolymer-input \
  --name PMMA_EGDMA_MODEST \
  --CRU '[*:1]CC(C)(C(=O)OC)[*:2]' \
  --branching-residue '[*:1]CC(C)(C(=O)O[*:2])[*:3]' \
  --branching-index 0 \
  --crosslinker '[*:1]CC[*:2]' \
  --CU-charge 0 \
  --starting-cap H --resp-cap CH3 --ending-cap H \
  --crosslinker-charge 0 \
  --run-foyer \
  --out-dir runs/pmma_egdma_modest/package
```

The graph-derived workflow schema resolves the branch/linker special bonds as
`CRB:O02-XLK:CX1` and `CRB:O02-XLK:CX2`; atom names are not hard-coded by the
downstream builder. A balanced 10% branch-endpoint smoke target is generated
with:

```bash
python -m crosspargen.cli copolymer-build \
  --package-dir runs/pmma_egdma_modest/package \
  --chains 4 --dp 20 --crosslinks 4
```

This contains 72 MMA precursor equivalents and four EGDMA molecules: 10% of
the 80 backbone sites are EGDMA-derived endpoints, while EGDMA is 5.26 mol% of
the 76 precursor molecules. The next size is `--chains 10 --dp 50
--crosslinks 25`, which preserves the same composition.

The remaining stages are:

```bash
python -m crosspargen.cli copolymer-resp \
  --package-dir runs/pmma_egdma_modest/package \
  --execute --orca orca --max-parallel 4 --nprocs-override 8
python -m crosspargen.cli copolymer-forcefield \
  --package-dir runs/pmma_egdma_modest/package
python -m crosspargen.cli copolymer-topology \
  --package-dir runs/pmma_egdma_modest/package --gmx gmx
python -m crosspargen.cli copolymer-cleanup \
  --package-dir runs/pmma_egdma_modest/package \
  --gmx gmx --lammps /path/to/lmp --mpiexec /path/to/matching/mpiexec \
  --jobs 32 --ntomp 8
```

Force-field generation preserves base-force-field gaps instead of hiding them
after an overlay is applied.  The auditable outputs are:

- `base_atom_typing_gaps.csv`
- `base_bonded_parameter_gaps.csv`
- `overlay_application_audit.csv` and `.json`
- `post_overlay_parameter_gaps.csv`
- `post_overlay_unresolved_gaps.csv`
- `base_forcefield_coverage.json`
- `forcefield_suitability.json`

Suitability is reported as `native`, `extended_validated`,
`extended_provisional`, or `unresolved`.  A topology can be runnable while
remaining non-production-ready; `grompp` success never converts a provisional
overlay into a native or validated force field.  Runtime missing-parameter
messages are copied into the post-overlay reports with their complete GROMACS
diagnostic lines.

`--lammps` and `--mpiexec` must come from compatible MPI installations. The
validated 4x20x4 run completed all ORCA/RESP, Foyer, RTP/improper, 8/8
special-bond, `grompp`, InterMol/LAMMPS soft, GPU GROMACS L-BFGS, and final QC
gates. After preserving the native `C_2/O_2` ester bonded classes, its final
`Fmax` was 78.340 kJ mol-1 nm-1 with zero bond, piercing,
angle, planarity, or missing-parameter failures.

## PE Aromatic Crosslink Workflow

The `goal_20260723_0` implementation accepts the requested shorthand inputs,
but does not silently repair an invalid aromatic string.  Build and Foyer-type
the chemical-input package with:

```bash
python -m crosspargen.cli pe-aromatic-input \
  --use-suggested-crosslinker \
  --run-foyer \
  --out-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package
```

The raw user crosslinker string `[*]c1ccc([*])ccc1` is intentionally validated
with RDKit and is not silently reinterpreted.  It fails as written because it
does not parse as the intended six-membered para-disubstituted aromatic ring.
With `--use-suggested-crosslinker`, the workflow explicitly records this and
uses the audited suggested form:

```text
[*:1]c1ccc([*:2])cc1
```

This command writes the ordinary PE `HEAD-REPEAT-TAIL` atom-typing model, the
residue-level crosslinked local atom-typing model, explicit atom provenance,
and four RESP/QM models.  The reviewed Foyer overlay assigns `opls_515` to the
isopropylbenzene-like branch CH environment while preserving the standard
OPLS-AA assignments elsewhere.

Run and constrain all four ORCA RESP calculations, then generate the GROMACS
force-field extension and target structure:

```bash
python -m crosspargen.cli pe-aromatic-resp \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package \
  --execute

python -m crosspargen.cli pe-aromatic-forcefield \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package

python -m crosspargen.cli pe-aromatic-build \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package
```

The RESP stage uses ORCA 6 native RESP values and then applies an exact
minimum-L2 projection onto the audited equivalent-atom and fragment/model
net-charge constraints.  Residue charges are rounded to three decimals while
preserving equivalence and exact residue charge; every correction is recorded.
Multiwfn availability is probed and recorded, but this run does not claim to
use Multiwfn for fitting: the selected, audited backend is ORCA-native RESP plus
the deterministic constraint projection.

With the portable installation, activate `crosspargen-gpu` before topology generation
and cleanup; its CUDA GROMACS is selected automatically. A site GROMACS module
remains a fallback for installations that intentionally omit the GPU YAML:

```bash
conda activate crosspargen-gpu

python -m crosspargen.cli pe-aromatic-topology \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package

python -m crosspargen.cli pe-aromatic-cleanup \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package \
  --jobs 32 --ntomp 8
```

`pe-aromatic-topology` verifies all 480 expected continuation bonds directly
in `topol.top` and runs a real `grompp` parameter gate.  Cleanup starts with
bond-length, all-bonds ring-piercing, and force-field-referenced angle QC.  If
defects exist it invokes the 50/50-tested push-ring, InterMol/LAMMPS soft, and
guided-recovery logic.  If the input is already clean, the soft stage is
skipped with an explicit audit.  An unconstrained three-dimensional GROMACS
L-BFGS EM targeting `Fmax < 100 kJ mol-1 nm-1` and final bond, piercing, angle,
and force QC are mandatory in both cases.

Run the requirement-by-requirement completion audit with:

```bash
python -m crosspargen.cli pe-aromatic-verify \
  --package-dir runs/pe_aromatic_crosslink_20260723_0/accepted_package
```

The verifier reruns compile/smoke/native regression checks, verifies old
reference-file hashes, and writes JSON, CSV, and Markdown completion audits.

Run the read-only regression evidence audit:

```bash
python -m crosspargen.cli audit-references \
  --project-root /path/to/crosspargen-workspace
```

Write a reproducible mainline run manifest:

```bash
python -m crosspargen.cli init-run --name ps_dvb_regression
```

The mainline retains read-only reference audits while implementing new workflow
stages under this directory.  Dated reference folders are never used as output
locations.

## Periodic 3D bulk networks

Use `--geometry-mode bulk3d --box-nm X Y Z` when creating the chemistry
package, then run `crosspargen bulk3d-build`. This mode uses xyz periodicity,
no walls, isotropic relaxation, and independent spatial plus topological
crosslink-uniformity gates. See [docs/BULK3D_WORKFLOW.md](docs/BULK3D_WORKFLOW.md)
for the complete contract and command.

## Primary-source chemistry benchmarks

Evidence-scoped force-field plus 10 nm dry2d runners are available for the
A01 PS/DCMB para-site model, A13 neutral-PAA/BDDE model, A19 cellulose-C6/BDDE
surrogate, and B16 periodic-SBR/S3 prototype. Each has a no-argument nohup
submitter under `scripts/benchmarks/`. A47 PDMS remains blocked pending an
audited dedicated Si/O force-field backend. See
[docs/benchmarks/t2_primary_source_models.md](docs/benchmarks/t2_primary_source_models.md)
for the chemistry contracts, limitations, and commands.
