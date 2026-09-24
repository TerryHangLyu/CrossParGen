# LAMMPS soft-overlap cleanup handoff

## Purpose

Use the already validated xpoly InterMol/LAMMPS path to remove severe atomic
overlap without changing molecular connectivity. The LAMMPS soft result is an
intermediate geometry, not a production MD structure. It must be converted
back to GROMACS and minimized with the ordinary force field before acceptance.

## Required inputs

The new run must start from both:

- a GROMACS coordinate file, normally `conf.gro`;
- its complete and matching `topol.top`, including all reachable force-field
  includes.

Never infer bonded terms from the GRO file, and never run soft cleanup from
coordinates alone. Confirm before conversion that `gmx grompp` accepts this
coordinate/topology pair and that the atom count and order match.

## Authoritative local references

- `xpoly_mainline_20260902/docs/dry_2d_membrane_playbook.md`, section 7;
- `xpoly_mainline_20260902/scripts/run_make_dry_style_cleanup.py`;
- `pe_cc_smoke/run_ring_align_intermol_soft_loop.py`, especially
  `write_intermol_soft_input()`;
- `pe_cc_smoke/run_intermol_compat.py`;
- `pe_cc_smoke/lammps_soft_relax.py`;
- `xpoly_mainline_20260902/xpoly_mainline/lammps_acceleration.py`.

Do not replace these with a newly invented converter while debugging a new
structure.

## What the soft stage does

InterMol reads the complete GROMACS topology and writes LAMMPS data and input
files. xpoly retains the InterMol-derived:

- `bond_style` and every bond term;
- `angle_style` and every angle term;
- `dihedral_style`, proper torsions, and impropers;
- `special_bonds`, including the OPLS 1-4 convention.

Only the nonbonded pair interaction is temporarily replaced by a finite soft
repulsion. In LAMMPS `units real`, its amplitude is in kcal/mol and its cutoff
is in Angstrom. Unlike Lennard-Jones repulsion, it remains finite at zero
distance, allowing initially overlapping atoms to separate without an
infinite force.

Do not copy LigParGen/GROMACS bonded parameters manually into a new LAMMPS
input. Do not silently combine the soft pair style with the original
Lennard-Jones/Coulomb interactions unless that new hybrid protocol is
separately designed and validated.

## Select the correct profile

### Local overlap repair for a single chain or 3D bulk structure

Use the existing `nve_limit` profile:

- no membrane z walls;
- no pressure coupling;
- `pair_style soft 2.5`;
- soft amplitude `A = 20 kcal/mol`;
- initial conjugate-gradient minimization;
- 300 K `fix nve/limit 0.05` for 5000 steps by default;
- final conjugate-gradient minimization.

This is the safer first choice when the task is only to remove local overlap.
Generate it through the existing `write_intermol_soft_input()` implementation
with:

```text
profile="nve_limit"
run_steps=5000
soft_a=20.0
soft_cutoff_a=2.5
with_walls=False
comm_cutoff_a=40.0
```

Do not use the 2D NPT profile for an isolated chain merely because it already
exists.

### Formal dry 2D membrane cleanup

Use the validated `production_20260702` profile only for an actual dry 2D
film:

- soft amplitude `A = 5 kcal/mol`;
- soft cutoff `1.0 A`;
- z walls;
- initial CG minimization;
- 1000 K, x/y-coupled NPT at 1 atm (`units real`; approximately 1.013 bar);
- 1 fs timestep for 200,000 steps (200 ps);
- final CG minimization;
- rotating restart files every 10,000 steps.

The 2D workflow is periodic in x/y. Its temporary LAMMPS representation uses
periodic xyz plus z walls, followed by bonded z-image restoration and the
final GROMACS `pbc=xy` gate. Do not accept the raw LAMMPS box as the final 2D
membrane box.

## Existing formal 2D commands

Set absolute input paths and always use a new work directory:

```bash
ROOT=/path/to/xpoly-workspace
XPOLY="$ROOT/xpoly_mainline_20260902"
PY=/path/to/miniconda3/envs/xpoly-gpu-20260902/bin/python
LMP=/path/to/miniconda3/envs/xpoly-lammps/bin/lmp
MPIEXEC=/path/to/miniconda3/envs/xpoly-lammps/bin/mpiexec

SOURCE_GRO=/absolute/path/to/conf.gro
SOURCE_TOP=/absolute/path/to/topol.top
WORK=/absolute/path/to/new_soft_cleanup_run

"$PY" "$XPOLY/scripts/run_make_dry_style_cleanup.py" prepare \
  --workdir "$WORK" \
  --source-gro "$SOURCE_GRO" \
  --source-top "$SOURCE_TOP" \
  --intermol-python "$PY" \
  --lammps "$LMP" \
  --mpiexec "$MPIEXEC" \
  --lammps-ranks 8 \
  --lammps-acceleration auto \
  --lammps-gpu-id 0 \
  --run-steps 200000 \
  --system SYSTEM_NAME

"$PY" "$XPOLY/scripts/run_make_dry_style_cleanup.py" lammps \
  --workdir "$WORK" \
  --intermol-python "$PY" \
  --lammps "$LMP" \
  --mpiexec "$MPIEXEC" \
  --lammps-ranks 8 \
  --lammps-acceleration auto \
  --lammps-gpu-id 0 \
  --run-steps 200000 \
  --system SYSTEM_NAME
```

The first command performs conversion and writes `prepare_audit.json`. The
second performs capability-based GPU/KOKKOS/CPU selection, runs LAMMPS,
converts the final data back to GRO, centers the film in z, and writes
`lammps_stage_audit.json`.

For a local single-chain or bulk repair, reuse the same InterMol conversion
but have the Codex window call the existing `write_intermol_soft_input()` with
the `nve_limit` settings above. It should create a small generic wrapper rather
than modifying the formal 2D profile.

## Mandatory pre-run checks

1. Preserve the original inputs; write everything to a new directory.
2. Confirm `gmx grompp` succeeds before InterMol conversion.
3. Confirm InterMol produced both `.lmp` data and `.input` files.
4. Confirm the generated input contains bond, angle, dihedral, improper when
   applicable, and `special_bonds` styles copied from InterMol.
5. Adjust LAMMPS z bounds to contain all atoms with margin.
6. Count out-of-box atoms and compare direct and minimum-image bond lengths.
7. Reject an extreme minimum-image bonded separation before starting LAMMPS.
8. Record LAMMPS version, executable, accelerator, ranks, parameters, input
   hashes, and output hashes.

## Mandatory LAMMPS health gates

Reject the run if any of these occurs:

- nonzero LAMMPS return code;
- `Lost atoms`;
- `Bond atoms ... missing`;
- `Non-numeric` error;
- any `ERROR:` line;
- dangerous neighbor builds;
- missing or empty `soft_min.lammps-data`;
- missing or empty `soft_min.lammpstrj`;
- no `Total wall time` in `log.lammps`.

Do not treat a completed process as success without these checks.

## Conversion back and final acceptance

Convert atom coordinates back using the original GRO as the atom-name and
residue-order template. Then run ordinary-force-field GROMACS EM. Soft
potential energy and force values are not comparable to the final GROMACS
force field and cannot serve as final validation.

At minimum require after GROMACS EM:

- missing bond parameters = 0;
- missing angle parameters = 0;
- bond failures = 0;
- severe angle failures = 0;
- ring-piercing count = 0;
- finite coordinates and unchanged atom count;
- expected covalent connectivity preserved;
- `Fmax < 500 kJ mol-1 nm-1` (prefer the tighter workflow target when it
  converges).

For a 2D membrane additionally require no z-crossing bonded images,
out-of-box atoms = 0, correct xy-only geometry treatment, and one connected
non-counterion network when the chemistry is intended to form one network.

## Prompt for another Codex window

```text
Please read
/path/to/xpoly-workspace/xpoly_mainline_20260902/docs/lammps_soft_overlap_handoff_20260906.md
before doing any work. Use the existing xpoly InterMol/LAMMPS implementation,
not a newly handwritten force-field converter. First inspect my matching GRO
and complete GROMACS topology and run a pre-conversion grompp gate. If this is
a single-chain or 3D local-overlap task, use the existing nve_limit soft
profile (CG -> 300 K nve/limit -> CG, no z walls or NPT). If it is a dry 2D
membrane, use the validated production_20260702 profile and restore the 2D
bonded images afterward. Preserve all InterMol-derived bonded, improper, and
special_bonds terms; only temporarily replace nonbonded interactions with the
soft pair potential. Work in a new directory, record commands and hashes, run
all LAMMPS engine-health gates, convert back using the original GRO atom-order
template, then run ordinary GROMACS EM and final bond/angle/piercing/
connectivity QC. Do not accept the raw soft-potential output as a final
physical structure.
```
