# Periodic 3D Crosslinked Bulk Workflow

`bulk3d` is a separate geometry mode. It does not reuse the membrane assumptions
of xy-only periodicity, nonperiodic z, or van der Waals walls.

## Chemistry and target contract

Add these options to the normal `copolymer-input` command:

```bash
--geometry-mode bulk3d \
--box-nm 12.0 12.0 12.0 \
--chains 10 \
--cus-per-chain 150 \
--crosslinks 120
```

The three box lengths describe the initial orthorhombic packing cell. They are
not fixed production dimensions: isotropic pressure coupling may change all
three lengths during relaxation.

After the RESP and force-field package exists, run:

```bash
crosspargen bulk3d-build \
  --chemistry-package ./EXAMPLE_LIGPARGEN_RESP.cpgpkg \
  --run-dir ./runs/example/bulk3d \
  --system-label EXAMPLE \
  --chains 10 \
  --cus-per-chain 150 \
  --crosslinks 120 \
  --box-nm 12.0 12.0 12.0 \
  --candidate-count 1 \
  --gromacs-ntomp 12 \
  --lammps-cpu-ranks 12 \
  --lammps-gpu-ranks 1 \
  --lammps-kokkos-threads 1 \
  --lammps-gpu-architecture sm_89 \
  --execute-topology \
  --execute-cleanup \
  --execute-formal-annealing
```

`--package-dir ./runs/example/package` remains available for legacy mutable
packages. A validated `.cpgpkg` is preferred for repeated or cross-machine
construction because it SHA256-locks the complete chemistry and force-field
payload and is also accepted by `dry2d-build`.

The scale and box options may be omitted from `bulk3d-build` when they were
stored by `copolymer-input`. Explicit values that conflict with the stored
target contract are rejected.

`--gromacs-ntomp` controls every GROMACS stage as one thread-MPI rank with the
requested OpenMP thread count. `--lammps-cpu-ranks` independently controls
CPU-only bulk cleanup ranks; `--lammps-gpu-ranks` and
`--lammps-kokkos-threads` describe the GPU path without overloading that CPU
count. The legacy `--lammps-ranks` option aliases CPU ranks only. CrossParGen validates these
against the current process affinity and records them in
`package/runtime_resources.json`; these runtime settings are not part of the
portable chemistry package or its chemical fingerprint.

## Geometry policy

The bulk workflow uses:

- xyz periodic chain packing and overlap distances;
- xyz minimum-image crosslink candidate distances;
- periodic crosslink centers in a 2 x 2 x 2 spatial grid;
- crosslinks through every periodic face, including z;
- no walls and no slab recentering;
- isotropic C-rescale pressure coupling during formal bulk annealing.

The bulk InterMol/LAMMPS soft stage normally uses 8 CPU MPI ranks. Every rank
is pinned by the same validated affinity implementation used by formal dry2d
cleanup. The eligible physical cores come from `CROSSPARGEN_CPU_IDS`,
`CPU_CORES`, or the parent process affinity. Inherited `OMP_PROC_BIND` and
`OMP_PLACES` are removed only from the LAMMPS child environment and each rank
runs with `OMP_NUM_THREADS=1`.

Each attempt writes a prefix-specific `*_mpi_affinity_audit.json` containing
the selected core, PID, global/local rank, and `Cpus_allowed_list`. Affinity or
resource failures are hard errors and never trigger serial fallback. Once the
affinity audit has passed, a LAMMPS geometry or communication-domain failure
may still use the existing guarded serial retry when that call explicitly
enables `allow_serial_fallback`.

## Uniformity gates

The selector must satisfy all of the following before reaction application:

- exact crosslink and endpoint counts;
- no endpoint reuse and no intrachain crosslink;
- identical endpoint quota on every chain;
- minimum chain-pair coverage;
- minimum partner degree per chain;
- maximum multiplicity for any chain pair;
- bounded CV and count span for crosslink centers over the 3D grid;
- bounded CV and count span for selected endpoints over the 3D grid.

After annealing, `bulk3d_uniformity_qc.json` recomputes crosslink-center and
polymer-atom occupancy in the periodic 3D grid. Final publication additionally
requires parameter completeness, valid special bonds, zero bond/angle failures,
zero piercing events, accepted connected-network topology, and converged EM.

Accepted output is published under:

```text
package/make_bulk_crosslinked/
```

The directory contains the selected `.gro`, topology and local includes, force
field directory, selector audit, and `bulk3d_stage_complete.json`.
