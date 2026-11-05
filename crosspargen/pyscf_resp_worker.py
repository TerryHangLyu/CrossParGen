from __future__ import annotations

import argparse
import json
import os
import platform
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


BOHR_ANGSTROM = 0.529177210903
VDW_RADII_ANGSTROM = {
    # ORCA CHELPG defaults, retained to keep the new backend close to the
    # validated native-ORCA RESP protocol.
    "H": 1.30,
    "B": 2.00,
    "C": 2.00,
    "N": 1.83,
    "O": 1.72,
    "F": 1.72,
    "P": 2.15,
    "S": 2.16,
    "Cl": 2.05,
    "Br": 2.16,
    "I": 2.32,
}


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _read_xyz(path: Path) -> list[tuple[str, tuple[float, float, float]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0])
    atoms = [
        (row.split()[0], tuple(float(value) for value in row.split()[1:4]))
        for row in lines[2 : 2 + count]
    ]
    if len(atoms) != count:
        raise ValueError(f"Expected {count} atoms in {path}, found {len(atoms)}")
    return atoms


def _write_xyz(path: Path, mol, comment: str) -> None:
    coordinates = mol.atom_coords(unit="Angstrom")
    lines = [str(mol.natm), comment]
    for index, xyz in enumerate(coordinates):
        lines.append(
            f"{mol.atom_symbol(index):2s} {xyz[0]: .12f} {xyz[1]: .12f} {xyz[2]: .12f}"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _chelpg_grid(
    mol, spacing_angstrom: float = 0.30, cutoff_angstrom: float = 2.80
) -> np.ndarray:
    """Build the regular CHELPG shell used by the established ORCA protocol."""
    coordinates = mol.atom_coords(unit="Angstrom")
    symbols = [mol.atom_symbol(index) for index in range(mol.natm)]
    radii = np.asarray([VDW_RADII_ANGSTROM.get(symbol, 1.80) for symbol in symbols])
    axes = [
        np.arange(
            np.min(coordinates[:, dimension]) - cutoff_angstrom,
            np.max(coordinates[:, dimension]) + cutoff_angstrom + 0.1 * spacing_angstrom,
            spacing_angstrom,
        )
        for dimension in range(3)
    ]
    candidates = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    accepted: list[np.ndarray] = []
    for start in range(0, len(candidates), 10000):
        points = candidates[start : start + 10000]
        distances = np.linalg.norm(
            points[:, None, :] - coordinates[None, :, :], axis=2
        )
        in_outer_shell = np.min(distances, axis=1) <= cutoff_angstrom + 1.0e-8
        outside_atoms = np.all(distances >= radii[None, :] - 1.0e-8, axis=1)
        accepted.append(points[in_outer_shell & outside_atoms])
    result = np.concatenate(accepted, axis=0)
    if not len(result):
        raise RuntimeError("No CHELPG ESP points were generated")
    return result / BOHR_ANGSTROM


def _electrostatic_potential(mol, density, points_bohr, batch_size: int = 256):
    from pyscf import df, gto

    density = np.asarray(density)
    if density.ndim == 3:
        density = np.sum(density, axis=0)
    atom_coords = mol.atom_coords(unit="Bohr")
    atom_charges = mol.atom_charges()
    values = []
    for start in range(0, len(points_bohr), batch_size):
        points = points_bohr[start : start + batch_size]
        nuclear = np.sum(
            atom_charges[None, :]
            / np.linalg.norm(points[:, None, :] - atom_coords[None, :, :], axis=2),
            axis=1,
        )
        fake_molecule = gto.fakemol_for_charges(points)
        integrals = df.incore.aux_e2(mol, fake_molecule)
        electronic = np.einsum("ijp,ij->p", integrals, density, optimize=True)
        values.append(nuclear - electronic)
    return np.concatenate(values)


def _fit_hyperbolic_resp(
    design: np.ndarray,
    potential: np.ndarray,
    total_charge: float,
    weight_a: float = 0.0005,
    parameter_b: float = 0.1,
) -> tuple[np.ndarray, dict]:
    normal = design.T @ design
    target = design.T @ potential
    atom_count = design.shape[1]
    charges = np.full(atom_count, total_charge / atom_count)
    ones = np.ones((atom_count, 1))
    for iteration in range(1, 201):
        restraint = weight_a / np.sqrt(charges * charges + parameter_b * parameter_b)
        kkt = np.block(
            [[normal + np.diag(restraint), ones], [ones.T, np.zeros((1, 1))]]
        )
        updated = np.linalg.solve(kkt, np.r_[target, total_charge])[:-1]
        if np.max(np.abs(updated - charges)) < 1.0e-12:
            return updated, {"solver": "IRLS_KKT", "iterations": iteration}
        charges = updated

    kkt = np.block([[normal, ones], [ones.T, np.zeros((1, 1))]])
    initial = np.linalg.lstsq(kkt, np.r_[target, total_charge], rcond=1.0e-12)[0][:-1]

    def expand(reduced: np.ndarray) -> np.ndarray:
        return np.r_[reduced, total_charge - np.sum(reduced)]

    def objective(reduced: np.ndarray):
        full = expand(reduced)
        value = full @ normal @ full - 2.0 * full @ target
        value += 2.0 * weight_a * np.sum(
            np.sqrt(full * full + parameter_b * parameter_b) - parameter_b
        )
        gradient = 2.0 * (normal @ full - target)
        gradient += 2.0 * weight_a * full / np.sqrt(
            full * full + parameter_b * parameter_b
        )
        return float(value), gradient[:-1] - gradient[-1]

    result = minimize(
        objective,
        initial[:-1],
        method="L-BFGS-B",
        jac=True,
        options={"ftol": 1.0e-15, "gtol": 1.0e-10, "maxiter": 10000},
    )
    solver = "charge_eliminated_L-BFGS-B"
    attempts = [
        {
            "solver": solver,
            "success": bool(result.success),
            "message": str(result.message),
            "iterations": int(result.nit),
            "max_abs_gradient": float(np.max(np.abs(result.jac))),
        }
    ]
    if not result.success and np.max(np.abs(result.jac)) > 1.0e-6:
        # The RESP objective is convex, but L-BFGS-B can terminate with an
        # abnormal line-search result for ill-conditioned CHELPG design
        # matrices.  Use the exact positive-definite reduced Hessian as a
        # deterministic second solver before rejecting an otherwise valid ESP.
        transform = np.vstack(
            [np.eye(atom_count - 1), -np.ones((1, atom_count - 1))]
        )

        def hessian(reduced: np.ndarray) -> np.ndarray:
            full = expand(reduced)
            restraint_curvature = (
                2.0
                * weight_a
                * parameter_b
                * parameter_b
                / np.power(full * full + parameter_b * parameter_b, 1.5)
            )
            full_hessian = 2.0 * normal + np.diag(restraint_curvature)
            return transform.T @ full_hessian @ transform

        retry = minimize(
            objective,
            result.x,
            method="trust-exact",
            jac=True,
            hess=hessian,
            options={"gtol": 1.0e-10, "maxiter": 10000},
        )
        retry_gradient = float(np.max(np.abs(retry.jac)))
        attempts.append(
            {
                "solver": "charge_eliminated_trust-exact",
                "success": bool(retry.success),
                "message": str(retry.message),
                "iterations": int(retry.nit),
                "max_abs_gradient": retry_gradient,
            }
        )
        if not retry.success and retry_gradient > 1.0e-6:
            raise RuntimeError(
                "RESP fit failed after L-BFGS-B and trust-exact: "
                f"{retry.message}"
            )
        result = retry
        solver = "charge_eliminated_trust-exact"
    return expand(result.x), {
        "solver": solver,
        "iterations": int(result.nit),
        "attempts": attempts,
    }


def _build_method(
    mol, *, engine: str, grid_level: int, integral_algorithm: str
):
    from pyscf import dft

    if integral_algorithm not in {"density-fitting", "ao-direct"}:
        raise ValueError(f"Unknown integral algorithm: {integral_algorithm}")
    method = dft.UKS(mol) if mol.spin else dft.RKS(mol)
    if integral_algorithm == "density-fitting":
        method = method.density_fit()
    method.xc = "b3lyp"
    method.grids.level = grid_level
    method.conv_tol = 1.0e-9
    method.conv_tol_grad = 1.0e-6
    method.max_cycle = 200
    if engine == "gpu":
        import gpu4pyscf  # noqa: F401

        method = method.to_gpu()
    return method


def _record_method_runtime(
    audit: dict, *, stage: str, method, integral_algorithm: str
) -> None:
    module = type(method).__module__
    runtime = {
        "class": f"{module}.{type(method).__name__}",
        "integral_algorithm": integral_algorithm.replace("-", "_"),
        "with_df": getattr(method, "with_df", None) is not None,
    }
    if integral_algorithm == "ao-direct" and (
        ".df." in module or runtime["with_df"]
    ):
        raise RuntimeError(
            "AO-direct invariant failed: method retained density fitting "
            f"at stage {stage}: {runtime['class']}"
        )
    audit.setdefault("method_runtime", {})[stage] = runtime


def _gpu_probe() -> dict:
    import cupy
    import gpu4pyscf
    import pyscf

    free_bytes, total_bytes = cupy.cuda.runtime.memGetInfo()
    return {
        "available": True,
        "device_count": int(cupy.cuda.runtime.getDeviceCount()),
        "free_bytes": int(free_bytes),
        "total_bytes": int(total_bytes),
        "pyscf_version": pyscf.__version__,
        "gpu4pyscf_version": gpu4pyscf.__version__,
        "cupy_version": cupy.__version__,
    }


def _preflight(args) -> int:
    audit = {"created_at": time.time(), "hostname": platform.node(), "success": False}
    try:
        from pyscf import gto, lib

        lib.num_threads(args.threads)
        mol = gto.M(
            atom=_read_xyz(args.xyz),
            unit="Angstrom",
            charge=args.charge,
            spin=args.multiplicity - 1,
            basis=args.basis,
            cart=False,
            max_memory=args.memory_mb,
            verbose=0,
        )
        audit.update(
            {
                "success": True,
                "atom_count": mol.natm,
                "basis_functions": mol.nao_nr(),
                "gpu": _gpu_probe(),
            }
        )
    except Exception as error:
        audit.update(
            {
                "error_type": type(error).__name__,
                "error": str(error),
                "traceback": traceback.format_exc(),
            }
        )
    _write_json(args.audit, audit)
    return 0 if audit["success"] else 1


def _run(args) -> int:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    audit_path = args.out_dir / "audit.json"
    log_path = args.out_dir / "pyscf.log"
    audit = {
        "backend": "GPU4PySCF" if args.engine == "gpu" else "PySCF",
        "engine": args.engine,
        "functional": "B3LYP",
        "opt_basis": args.opt_basis,
        "resp_basis": args.resp_basis,
        "phase": "gas",
        "solvent_model": None,
        "integral_algorithm": args.integral_algorithm.replace("-", "_"),
        "density_fitting": args.integral_algorithm == "density-fitting",
        "threads": args.threads,
        "memory_mb": args.memory_mb,
        "input_xyz": str(args.xyz.resolve()),
        "charge": args.charge,
        "multiplicity": args.multiplicity,
        "frequency_requested": args.freq == "yes",
        "frequency_completed": False,
        "frequency_summary": {
            "accepted": None if args.freq == "no" else False,
            "skipped": args.freq == "no",
            "reason": "disabled_by_cli" if args.freq == "no" else None,
        },
        "hostname": platform.node(),
        "success": False,
    }
    start = time.perf_counter()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(args.threads)
    old_stdout = os.sys.stdout
    try:
        from pyscf import gto, lib
        from pyscf.geomopt.geometric_solver import optimize
        from pyscf.hessian import thermo

        lib.num_threads(args.threads)
        with log_path.open("w", encoding="utf-8", buffering=1) as log:
            os.sys.stdout = log
            mol = gto.M(
                atom=_read_xyz(args.xyz),
                unit="Angstrom",
                charge=args.charge,
                spin=args.multiplicity - 1,
                basis=args.opt_basis,
                cart=False,
                max_memory=args.memory_mb,
                verbose=4,
            )
            audit.update({"atom_count": mol.natm, "opt_basis_functions": mol.nao_nr()})
            method = _build_method(
                mol,
                engine=args.engine,
                grid_level=args.grid_level,
                integral_algorithm=args.integral_algorithm,
            )
            _record_method_runtime(
                audit,
                stage="initial_optimization_scf",
                method=method,
                integral_algorithm=args.integral_algorithm,
            )
            _record_method_runtime(
                audit,
                stage="optimization_gradient",
                method=method.nuc_grad_method(),
                integral_algorithm=args.integral_algorithm,
            )
            initial_density = None
            if args.density_checkpoint and args.density_checkpoint.exists():
                candidate = np.load(args.density_checkpoint)
                accepted_shapes = {
                    (mol.nao_nr(), mol.nao_nr()),
                    (2, mol.nao_nr(), mol.nao_nr()),
                }
                if candidate.shape in accepted_shapes:
                    initial_density = candidate
                    audit["density_checkpoint_loaded"] = str(args.density_checkpoint)
            energy = method.kernel(dm0=initial_density)
            if not method.converged:
                raise RuntimeError("Initial B3LYP SCF did not converge")
            audit["initial_energy_hartree"] = float(energy)

            checkpoint_xyz = args.out_dir / "optimization_checkpoint.xyz"
            checkpoint_density = args.out_dir / "optimization_density.npy"
            progress_path = args.out_dir / "optimization_progress.json"

            def checkpoint(environment):
                current_mol = environment["mol"]
                cycle = int(environment["self"].cycle)
                gradients = np.asarray(environment["gradients"])
                scanner = environment["g_scanner"]
                scf_method = getattr(scanner, "base", scanner)
                density = scf_method.make_rdm1()
                if hasattr(density, "get"):
                    density = density.get()
                np.save(checkpoint_density, np.asarray(density))
                _write_xyz(checkpoint_xyz, current_mol, f"optimization checkpoint {cycle}")
                _write_json(
                    progress_path,
                    {
                        "cycle": cycle,
                        "energy_hartree": float(environment["energy"]),
                        "gradient_max_hartree_per_bohr": float(np.max(np.abs(gradients))),
                    },
                )

            optimized_mol = optimize(
                method,
                maxsteps=args.max_opt_steps,
                assert_convergence=True,
                callback=checkpoint,
            )
            optimized_xyz = args.out_dir / "optimized.xyz"
            _write_xyz(optimized_xyz, optimized_mol, "B3LYP optimized geometry")
            audit["optimization_converged"] = True

            final_method = _build_method(
                optimized_mol,
                engine=args.engine,
                grid_level=args.grid_level,
                integral_algorithm=args.integral_algorithm,
            )
            _record_method_runtime(
                audit,
                stage="final_optimization_scf",
                method=final_method,
                integral_algorithm=args.integral_algorithm,
            )
            final_energy = final_method.kernel()
            if not final_method.converged:
                raise RuntimeError("Final B3LYP SCF did not converge")
            audit["final_energy_hartree"] = float(final_energy)
            final_density = final_method.make_rdm1()
            if hasattr(final_density, "get"):
                final_density = final_density.get()
            np.save(args.out_dir / "optimized_density.npy", np.asarray(final_density))

            if args.freq == "yes":
                hessian_method = final_method.Hessian()
                _record_method_runtime(
                    audit,
                    stage="hessian",
                    method=hessian_method,
                    integral_algorithm=args.integral_algorithm,
                )
                hessian = np.asarray(hessian_method.kernel())
                np.save(args.out_dir / "hessian.npy", hessian)
                analysis = thermo.harmonic_analysis(
                    optimized_mol, hessian, imaginary_freq=True
                )
                frequencies = np.asarray(analysis["freq_wavenumber"]).real
                np.savetxt(args.out_dir / "frequencies_cm-1.txt", frequencies)
                significant = sorted(
                    float(value) for value in frequencies if value < -20.0
                )
                audit["frequency_summary"] = {
                    "frequency_count": len(frequencies),
                    "minimum_frequency_cm-1": float(np.min(frequencies)),
                    "negative_frequencies_cm-1": sorted(
                        float(value) for value in frequencies if value < 0.0
                    ),
                    "significant_imaginary_threshold_cm-1": -20.0,
                    "significant_imaginary_frequencies_cm-1": significant,
                    "accepted": not significant,
                    "skipped": False,
                }
                audit["frequency_completed"] = True

            esp_mol = gto.M(
                atom=_read_xyz(optimized_xyz),
                unit="Angstrom",
                charge=args.charge,
                spin=args.multiplicity - 1,
                basis=args.resp_basis,
                cart=False,
                max_memory=args.memory_mb,
                verbose=4,
            )
            audit["resp_basis_functions"] = esp_mol.nao_nr()
            esp_method = _build_method(
                esp_mol,
                engine=args.engine,
                grid_level=args.grid_level,
                integral_algorithm=args.integral_algorithm,
            )
            _record_method_runtime(
                audit,
                stage="resp_scf",
                method=esp_method,
                integral_algorithm=args.integral_algorithm,
            )
            esp_energy = esp_method.kernel()
            if not esp_method.converged:
                raise RuntimeError("RESP-stage B3LYP SCF did not converge")
            esp_density = esp_method.make_rdm1()
            if hasattr(esp_density, "get"):
                esp_density = esp_density.get()
            np.save(args.out_dir / "resp_density.npy", np.asarray(esp_density))
            points = _chelpg_grid(
                esp_mol,
                spacing_angstrom=args.esp_grid_spacing,
                cutoff_angstrom=args.esp_point_cutoff,
            )
            potential = _electrostatic_potential(esp_mol, esp_density, points)
            coordinates = esp_mol.atom_coords(unit="Bohr")
            design = 1.0 / np.linalg.norm(
                points[:, None, :] - coordinates[None, :, :], axis=2
            )
            np.savez_compressed(
                args.out_dir / "esp_grid.npz",
                points_bohr=points,
                potential_hartree_per_e=potential,
            )
            charges, fit_audit = _fit_hyperbolic_resp(
                design,
                potential,
                float(args.charge),
                weight_a=args.respwa,
                parameter_b=args.respwb,
            )
            raw_path = args.out_dir / "raw_resp_charges.json"
            _write_json(
                raw_path,
                {
                    "charges": [float(value) for value in charges],
                    "total_charge": float(np.sum(charges)),
                    "respwa": args.respwa,
                    "respwb": args.respwb,
                    **fit_audit,
                },
            )
            audit.update(
                {
                    "resp_table_present": True,
                    "raw_resp_charges": str(raw_path),
                    "esp_point_count": len(points),
                    "esp_grid": {
                        "scheme": "CHELPG",
                        "spacing_angstrom": args.esp_grid_spacing,
                        "point_cutoff_angstrom": args.esp_point_cutoff,
                        "atomic_radii_angstrom": VDW_RADII_ANGSTROM,
                    },
                    "esp_energy_hartree": float(esp_energy),
                    "resp_fit": fit_audit,
                    "terminated_normally": True,
                    "success": bool(
                        args.freq == "no"
                        or audit["frequency_summary"]["accepted"]
                    ),
                }
            )
    except Exception as error:
        audit.update(
            {
                "error_type": type(error).__name__,
                "error": str(error),
                "traceback": traceback.format_exc(),
            }
        )
    finally:
        os.sys.stdout = old_stdout
        audit["wall_seconds"] = time.perf_counter() - start
        _write_json(audit_path, audit)
    return 0 if audit["success"] else 1


def _run_resp_single_point(args) -> int:
    """Run only the RESP-basis single point and fit from a converged geometry."""

    args.out_dir.mkdir(parents=True, exist_ok=True)
    audit_path = args.out_dir / "audit.json"
    log_path = args.out_dir / "pyscf.log"
    audit = {
        "backend": "GPU4PySCF" if args.engine == "gpu" else "PySCF",
        "engine": args.engine,
        "functional": "B3LYP",
        "opt_basis": args.opt_basis,
        "resp_basis": args.resp_basis,
        "phase": "gas",
        "solvent_model": None,
        "integral_algorithm": args.integral_algorithm.replace("-", "_"),
        "density_fitting": args.integral_algorithm == "density-fitting",
        "threads": args.threads,
        "memory_mb": args.memory_mb,
        "input_xyz": str(args.xyz.resolve()),
        "charge": args.charge,
        "multiplicity": args.multiplicity,
        "optimization_converged": True,
        "optimization_reused": True,
        "optimization_reuse_source": str(args.xyz.resolve()),
        "frequency_requested": False,
        "frequency_completed": False,
        "frequency_summary": {
            "accepted": None,
            "skipped": True,
            "reason": "disabled_by_cli",
        },
        "resp_single_point_only": True,
        "success": False,
    }
    start = time.perf_counter()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(args.threads)
    old_stdout = os.sys.stdout
    try:
        from pyscf import gto, lib

        if args.freq != "no":
            raise RuntimeError(
                "--resp-single-point-only requires --freq no because no frequency "
                "checkpoint is being evaluated"
            )
        lib.num_threads(args.threads)
        with log_path.open("a", encoding="utf-8", buffering=1) as log:
            os.sys.stdout = log
            optimized_atoms = _read_xyz(args.xyz)
            esp_mol = gto.M(
                atom=optimized_atoms,
                unit="Angstrom",
                charge=args.charge,
                spin=args.multiplicity - 1,
                basis=args.resp_basis,
                cart=False,
                max_memory=args.memory_mb,
                verbose=4,
            )
            audit.update(
                {
                    "atom_count": esp_mol.natm,
                    "resp_basis_functions": esp_mol.nao_nr(),
                }
            )
            esp_method = _build_method(
                esp_mol,
                engine=args.engine,
                grid_level=args.grid_level,
                integral_algorithm=args.integral_algorithm,
            )
            _record_method_runtime(
                audit,
                stage="resp_scf",
                method=esp_method,
                integral_algorithm=args.integral_algorithm,
            )
            esp_energy = esp_method.kernel()
            if not esp_method.converged:
                raise RuntimeError("RESP-stage B3LYP SCF did not converge")
            esp_density = esp_method.make_rdm1()
            if hasattr(esp_density, "get"):
                esp_density = esp_density.get()
            np.save(args.out_dir / "resp_density.npy", np.asarray(esp_density))
            points = _chelpg_grid(
                esp_mol,
                spacing_angstrom=args.esp_grid_spacing,
                cutoff_angstrom=args.esp_point_cutoff,
            )
            potential = _electrostatic_potential(esp_mol, esp_density, points)
            coordinates = esp_mol.atom_coords(unit="Bohr")
            design = 1.0 / np.linalg.norm(
                points[:, None, :] - coordinates[None, :, :], axis=2
            )
            np.savez_compressed(
                args.out_dir / "esp_grid.npz",
                points_bohr=points,
                potential_hartree_per_e=potential,
            )
            charges, fit_audit = _fit_hyperbolic_resp(
                design,
                potential,
                float(args.charge),
                weight_a=args.respwa,
                parameter_b=args.respwb,
            )
            raw_path = args.out_dir / "raw_resp_charges.json"
            _write_json(
                raw_path,
                {
                    "charges": [float(value) for value in charges],
                    "total_charge": float(np.sum(charges)),
                    "respwa": args.respwa,
                    "respwb": args.respwb,
                    **fit_audit,
                },
            )
            audit.update(
                {
                    "resp_table_present": True,
                    "raw_resp_charges": str(raw_path),
                    "esp_point_count": len(points),
                    "esp_grid": {
                        "scheme": "CHELPG",
                        "spacing_angstrom": args.esp_grid_spacing,
                        "point_cutoff_angstrom": args.esp_point_cutoff,
                        "atomic_radii_angstrom": VDW_RADII_ANGSTROM,
                    },
                    "esp_energy_hartree": float(esp_energy),
                    "resp_fit": fit_audit,
                    "terminated_normally": True,
                    "success": True,
                }
            )
    except Exception as error:
        audit.update(
            {
                "error_type": type(error).__name__,
                "error": str(error),
                "traceback": traceback.format_exc(),
            }
        )
    finally:
        os.sys.stdout = old_stdout
        audit["wall_seconds"] = time.perf_counter() - start
        _write_json(audit_path, audit)
    return 0 if audit["success"] else 1


def _refit_existing_esp(args) -> int:
    """Recover RESP fitting from accepted geometry/frequency/density checkpoints."""
    args.out_dir = args.out_dir.expanduser().resolve()
    audit_path = args.out_dir / "audit.json"
    log_path = args.out_dir / "pyscf.log"
    optimized_xyz = args.out_dir / "optimized.xyz"
    density_path = args.out_dir / "resp_density.npy"
    if not audit_path.exists() or not optimized_xyz.exists() or not density_path.exists():
        raise RuntimeError(
            "RESP checkpoint recovery requires audit.json, optimized.xyz, and "
            "resp_density.npy in --out-dir"
        )
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    if not (
        audit.get("optimization_converged")
        and audit.get("frequency_completed")
        and audit.get("frequency_summary", {}).get("accepted")
    ):
        raise RuntimeError(
            "RESP checkpoint recovery requires an accepted optimization/frequency gate"
        )

    start = time.perf_counter()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(args.threads)
    old_stdout = os.sys.stdout
    try:
        from pyscf import gto, lib

        lib.num_threads(args.threads)
        with log_path.open("a", encoding="utf-8", buffering=1) as log:
            os.sys.stdout = log
            esp_mol = gto.M(
                atom=_read_xyz(optimized_xyz),
                unit="Angstrom",
                charge=args.charge,
                spin=args.multiplicity - 1,
                basis=args.resp_basis,
                cart=False,
                max_memory=args.memory_mb,
                verbose=4,
            )
            density = np.load(density_path)
            accepted_shapes = {
                (esp_mol.nao_nr(), esp_mol.nao_nr()),
                (2, esp_mol.nao_nr(), esp_mol.nao_nr()),
            }
            if density.shape not in accepted_shapes:
                raise RuntimeError(
                    f"RESP density shape {density.shape} does not match "
                    f"basis size {esp_mol.nao_nr()}"
                )
            points = _chelpg_grid(
                esp_mol,
                spacing_angstrom=args.esp_grid_spacing,
                cutoff_angstrom=args.esp_point_cutoff,
            )
            potential = _electrostatic_potential(esp_mol, density, points)
            np.savez_compressed(
                args.out_dir / "esp_grid.npz",
                points_bohr=points,
                potential_hartree_per_e=potential,
            )
            coordinates = esp_mol.atom_coords(unit="Bohr")
            design = 1.0 / np.linalg.norm(
                points[:, None, :] - coordinates[None, :, :], axis=2
            )
            charges, fit_audit = _fit_hyperbolic_resp(
                design,
                potential,
                float(args.charge),
                weight_a=args.respwa,
                parameter_b=args.respwb,
            )
            raw_path = args.out_dir / "raw_resp_charges.json"
            _write_json(
                raw_path,
                {
                    "charges": [float(value) for value in charges],
                    "total_charge": float(np.sum(charges)),
                    "respwa": args.respwa,
                    "respwb": args.respwb,
                    **fit_audit,
                },
            )
            for key in ("error", "error_type", "traceback"):
                audit.pop(key, None)
            audit.update(
                {
                    "resp_table_present": True,
                    "raw_resp_charges": str(raw_path),
                    "resp_basis_functions": esp_mol.nao_nr(),
                    "esp_point_count": len(points),
                    "esp_grid": {
                        "scheme": "CHELPG",
                        "spacing_angstrom": args.esp_grid_spacing,
                        "point_cutoff_angstrom": args.esp_point_cutoff,
                        "atomic_radii_angstrom": VDW_RADII_ANGSTROM,
                    },
                    "resp_fit": fit_audit,
                    "resp_checkpoint_recovery": {
                        "optimized_geometry": str(optimized_xyz),
                        "density_checkpoint": str(density_path),
                        "recomputed_scf": False,
                        "reason": "recover_after_resp_numerical_fit_failure",
                    },
                    "terminated_normally": True,
                    "success": True,
                    "wall_seconds_checkpoint_recovery": time.perf_counter() - start,
                }
            )
    except Exception as error:
        audit.update(
            {
                "success": False,
                "error_type": type(error).__name__,
                "error": str(error),
                "traceback": traceback.format_exc(),
                "wall_seconds_checkpoint_recovery": time.perf_counter() - start,
            }
        )
    finally:
        os.sys.stdout = old_stdout
        _write_json(audit_path, audit)
    return 0 if audit["success"] else 1


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--preflight", action="store_true")
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--xyz", type=Path, required=True)
    parser.add_argument("--charge", type=int, required=True)
    parser.add_argument("--multiplicity", type=int, default=1)
    parser.add_argument("--basis", default="6-31G(d,p)")
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--engine", choices=("gpu", "cpu"), default="gpu")
    parser.add_argument(
        "--integral-algorithm",
        choices=("density-fitting", "ao-direct"),
        default="density-fitting",
        help=(
            "Electron-repulsion integral route. density-fitting preserves the "
            "original fast GPU/CPU protocol; ao-direct avoids DF intermediates "
            "for lower GPU-memory use."
        ),
    )
    parser.add_argument("--opt-basis", default="6-31G(d,p)")
    parser.add_argument("--resp-basis", default="6-311++G(d,p)")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--memory-mb", type=int, default=64000)
    parser.add_argument(
        "--freq",
        choices=("yes", "no"),
        default="yes",
        help="Run the harmonic-frequency/Hessian stage after optimization.",
    )
    parser.add_argument("--grid-level", type=int, default=3)
    parser.add_argument("--max-opt-steps", type=int, default=300)
    parser.add_argument("--esp-grid-spacing", type=float, default=0.30)
    parser.add_argument("--esp-point-cutoff", type=float, default=2.80)
    parser.add_argument("--respwa", type=float, default=0.0005)
    parser.add_argument("--respwb", type=float, default=0.1)
    parser.add_argument("--density-checkpoint", type=Path)
    parser.add_argument(
        "--refit-existing-esp",
        action="store_true",
        help=(
            "Reuse accepted optimized.xyz/frequency audit and resp_density.npy "
            "from --out-dir, then regenerate CHELPG points and RESP fit only."
        ),
    )
    parser.add_argument(
        "--resp-single-point-only",
        action="store_true",
        help=(
            "Treat --xyz as an already converged geometry and run only the "
            "RESP-basis single point, CHELPG ESP, and RESP fit. Requires --freq no."
        ),
    )
    args = parser.parse_args()
    if args.preflight:
        if args.audit is None:
            parser.error("--preflight requires --audit")
        return _preflight(args)
    if args.out_dir is None:
        parser.error("a calculation requires --out-dir")
    if args.refit_existing_esp:
        return _refit_existing_esp(args)
    if args.resp_single_point_only:
        return _run_resp_single_point(args)
    return _run(args)


if __name__ == "__main__":
    raise SystemExit(main())
