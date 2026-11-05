"""Non-crosslinked, independently parameterized polymer blend assembly."""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
from typing import Any

import numpy as np

from .audit import read_json, utc_timestamp, write_json
from .dry_membrane_uniformity_qc import read_gro
from .fixed_z_box import DRY2D_INITIAL_PACKING_MARGIN_NM
from .gromacs_wall import provision_gromacs_wall_contract
from .polyconf_dry_builder import (
    DEFAULT_INITIAL_PACKING_ATOM_DENSITY_NM3,
    DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN,
    DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM,
    MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD,
    _periodic_overlap_tree,
    _random_rotation_matrix,
    _tree_overlap,
    _write_gro,
    load_uncrosslinked_chain_source,
    materialize_uncrosslinked_chain_source,
)
from .portable_package import resolve_build_package


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _source_identity(package: Path) -> dict[str, str]:
    from .dry2d_integrated import (
        OPTIONAL_DIRS, OPTIONAL_ROOT_FILES, REQUIRED_DIRS, REQUIRED_ROOT_FILES,
    )

    required = [package / name for name in REQUIRED_ROOT_FILES]
    contract_path = package / "uncrosslinked_chain_source" / "source.json"
    if not contract_path.is_file():
        raise FileNotFoundError(contract_path)
    contract = read_json(contract_path)
    source_dir = contract_path.parent.resolve()
    source_files = [source_dir / str(contract.get("chain_pdb", "chain.pdb")),
                    source_dir / str(contract.get("chain_audit", "chain.audit.json"))]
    if any(not path.resolve().is_relative_to(source_dir) for path in source_files):
        raise ValueError(f"Blend chain source escapes package: {contract_path}")
    required.extend([contract_path, *source_files])
    if any(not path.is_file() for path in required):
        raise FileNotFoundError(f"Incomplete blend chemistry package: {package}")
    files = [*required,
             *(package / name for name in OPTIONAL_ROOT_FILES if (package / name).is_file())]
    for name in (*REQUIRED_DIRS, *OPTIONAL_DIRS, "boss_direct", "ligpargen_full"):
        directory = package / name
        if directory.is_dir():
            files.extend(path for path in directory.rglob("*") if path.is_file())
    if any(path.is_symlink() for path in files):
        raise ValueError(f"Blend chemistry package contains symlinked input: {package}")
    return {str(path.relative_to(package)): _sha256(path) for path in sorted(set(files))}


def _section(line: str) -> str | None:
    match = re.fullmatch(r"\s*\[\s*([A-Za-z_]+)\s*\]\s*(?:;.*)?", line)
    return match.group(1).lower() if match else None


def _data_tokens(line: str) -> list[str]:
    return line.split(";", 1)[0].split()


def _defaults(forcefield: Path) -> tuple[str, ...]:
    section = ""
    values: list[tuple[str, ...]] = []
    for line in forcefield.read_text(encoding="utf-8").splitlines():
        section = _section(line) or section
        tokens = _data_tokens(line)
        if not tokens or line.lstrip().startswith((";", "[")):
            continue
        if line.lstrip().startswith("#include"):
            if tokens != ["#include", '"ffnonbonded.itp"'] and tokens != [
                "#include", '"ffbonded.itp"'
            ]:
                raise ValueError(f"Unsupported forcefield include in {forcefield}: {line}")
            continue
        if line.lstrip().startswith("#"):
            raise ValueError(f"Unsupported forcefield directive in {forcefield}: {line}")
        if section != "defaults":
            raise ValueError(f"Unsupported forcefield section in {forcefield}: {section}")
        values.append(tuple(tokens))
    if len(values) != 1:
        raise ValueError(f"Expected one [ defaults ] row in {forcefield}")
    return values[0]


def _atomtypes(path: Path) -> set[str]:
    section = ""
    names: set[str] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        section = _section(line) or section
        if line.lstrip().startswith("#"):
            raise ValueError(f"Unsupported preprocessor directive in {path}")
        tokens = _data_tokens(line)
        if section == "atomtypes" and tokens and not line.lstrip().startswith("["):
            if tokens[0] in names:
                raise ValueError(f"Duplicate atomtype {tokens[0]} in {path}")
            names.add(tokens[0])
    if not names:
        raise ValueError(f"No atomtypes in {path}")
    return names


def _rewrite_parameter_file(path: Path, names: dict[str, str]) -> str:
    type_columns = {
        "atomtypes": (0, 1),
        "nonbond_params": (0, 1),
        "pairtypes": (0, 1),
        "bondtypes": (0, 1),
        "constrainttypes": (0, 1),
        "angletypes": (0, 1, 2),
        "dihedraltypes": (0, 1, 2, 3),
        "cmaptypes": (0, 1, 2, 3, 4),
    }
    section = ""
    result: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("#"):
            raise ValueError(f"Unsupported preprocessor directive in {path}")
        section = _section(line) or section
        body, separator, comment = line.partition(";")
        tokens = body.split()
        if not tokens or body.lstrip().startswith("["):
            result.append(line)
        else:
            if section not in type_columns:
                raise ValueError(f"Unsupported force-field parameter section in {path}: {section}")
            for column in type_columns[section]:
                if column < len(tokens):
                    tokens[column] = names.get(tokens[column], tokens[column])
            result.append(" ".join(tokens) +
                          (f" ;{comment}" if separator else ""))
    return "\n".join(result) + "\n"


def merge_forcefields(forcefields: list[Path], destination: Path) -> list[dict[str, str]]:
    """Namespace atomtypes; fail if the force-field global defaults disagree."""
    if len(forcefields) < 2:
        raise ValueError("A blend requires at least two chain types")
    defaults = [_defaults(path / "forcefield.itp") for path in forcefields]
    if len(set(defaults)) != 1:
        raise ValueError("Incompatible GROMACS [ defaults ] across chain types")
    destination.mkdir(parents=True, exist_ok=True)
    mappings: list[dict[str, str]] = []
    nonbonded = []
    bonded = []
    for index, forcefield in enumerate(forcefields):
        for filename in ("ffnonbonded.itp", "ffbonded.itp"):
            if not (forcefield / filename).is_file():
                raise FileNotFoundError(forcefield / filename)
        names = {name: f"B{index:02d}_{name}" for name in
                 sorted(_atomtypes(forcefield / "ffnonbonded.itp"))}
        mappings.append(names)
        nonbonded.append(_rewrite_parameter_file(forcefield / "ffnonbonded.itp", names))
        bonded.append(_rewrite_parameter_file(forcefield / "ffbonded.itp", names))
    (destination / "forcefield.itp").write_text(
        "[ defaults ]\n" + " ".join(defaults[0]) + "\n"
        '#include "ffnonbonded.itp"\n#include "ffbonded.itp"\n',
        encoding="utf-8",
    )
    (destination / "ffnonbonded.itp").write_text("\n".join(nonbonded), encoding="utf-8")
    (destination / "ffbonded.itp").write_text("\n".join(bonded), encoding="utf-8")
    return mappings


def _rewrite_molecule_itp(path: Path, names: dict[str, str], molecule_name: str) -> tuple[int, float, float]:
    section = ""
    rows: list[str] = []
    atom_count = 0
    charge = 0.0
    mass = 0.0
    renamed = False
    for line in path.read_text(encoding="utf-8").splitlines():
        section = _section(line) or section
        tokens = _data_tokens(line)
        if tokens and not line.lstrip().startswith((";", "[", "#")):
            if section == "moleculetype" and not renamed:
                tokens[0] = molecule_name
                renamed = True
                line = " ".join(tokens)
            elif section == "atoms":
                if len(tokens) < 8 or tokens[1] not in names:
                    raise ValueError(f"Unknown atomtype in {path}: {line}")
                tokens[1] = names[tokens[1]]
                if len(tokens) > 8 and tokens[8] in names:
                    tokens[8] = names[tokens[8]]
                charge += float(tokens[6])
                mass += float(tokens[7])
                atom_count += 1
                line = " ".join(tokens)
        rows.append(line)
    if not renamed or atom_count == 0 or mass <= 0.0:
        raise ValueError(f"Incomplete molecule topology: {path}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return atom_count, charge, mass


def _single_chain_itp(topology: Path) -> Path:
    lines = topology.read_text(encoding="utf-8").splitlines()
    section = ""
    molecule_counts: list[int] = []
    for line in lines:
        section = _section(line) or section
        tokens = _data_tokens(line)
        if section == "molecules" and tokens and not line.lstrip().startswith((";", "[")):
            if len(tokens) != 2:
                raise ValueError(f"Invalid [ molecules ] row in {topology}: {line}")
            molecule_counts.append(int(tokens[1]))
    if molecule_counts != [1]:
        raise ValueError(f"Expected one chain molecule in {topology}: {molecule_counts}")
    includes = re.findall(r'^\s*#include\s+"(topol_[^"/]+\.itp)"',
                          "\n".join(lines), re.MULTILINE)
    molecule_starts = [index for index, line in enumerate(lines)
                       if _section(line) == "moleculetype"]
    if len(includes) == 1 and not molecule_starts:
        return topology.parent / includes[0]
    if includes or len(molecule_starts) != 1:
        raise ValueError(f"Expected exactly one molecule topology in {topology}")
    system_starts = [index for index, line in enumerate(lines)
                     if _section(line) == "system"]
    if len(system_starts) != 1 or system_starts[0] <= molecule_starts[0]:
        raise ValueError(f"Missing [ system ] after molecule topology in {topology}")
    molecule = topology.parent / "chain.itp"
    molecule.write_text(
        "\n".join(lines[molecule_starts[0]:system_starts[0]]) + "\n",
        encoding="utf-8",
    )
    return molecule


def _prepare_chain_topology(
    package_dir: Path, species_dir: Path, cus: int, gmx: str, index: int
) -> dict[str, Any]:
    source = load_uncrosslinked_chain_source(package_dir)
    if int(source["chain_audit_payload"].get("residue_count", -1)) != cus:
        source = materialize_uncrosslinked_chain_source(
            package_dir,
            system=str(source.get("system") or f"blend_{index}"),
            cus_per_chain=cus,
            box_nm=(20.0, 20.0, 20.0),
            random_seed=42,
        )
    forcefields = sorted((package_dir / "generated_forcefield").glob("*.ff"))
    if len(forcefields) != 1:
        raise ValueError(f"Expected one generated force field in {package_dir}")
    species_dir.mkdir(parents=True, exist_ok=True)
    command = [gmx, "pdb2gmx", "-f", str(source["chain_pdb_path"]),
               "-o", "chain.gro", "-p", "topol.top", "-ff",
               forcefields[0].name.removesuffix(".ff"), "-water", "none"]
    env = {**os.environ, "GMXLIB": str((package_dir / "generated_forcefield").resolve())}
    result = subprocess.run(command, cwd=species_dir, env=env, capture_output=True, text=True)
    (species_dir / "pdb2gmx.log").write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"Species {index} pdb2gmx failed; see {species_dir / 'pdb2gmx.log'}")
    top = species_dir / "topol.top"
    molecule_itp = _single_chain_itp(top)
    molecule_name = f"BLEND_{index:02d}"
    atom_count, charge, mass = _rewrite_molecule_itp(
        molecule_itp,
        {name: f"B{index:02d}_{name}" for name in
         _atomtypes(forcefields[0] / "ffnonbonded.itp")},
        molecule_name,
    )
    atoms, coords, _box = read_gro(species_dir / "chain.gro")
    if len(atoms) != atom_count or len({int(atom["resid"]) for atom in atoms}) != cus:
        raise ValueError(f"Species {index} topology/GRO/CU count mismatch")
    if abs(charge) > 1.0e-5:
        raise ValueError(f"Species {index} has net charge {charge}; blend counterions not yet supported")
    for itp in species_dir.rglob("*.itp"):
        for include in re.findall(r'^\s*#include\s+"([^"]+)"',
                                  itp.read_text(encoding="utf-8"), re.MULTILINE):
            if Path(include).is_absolute() or ".." in Path(include).parts or not (itp.parent / include).is_file():
                raise ValueError(f"Unresolved species topology include: {itp}: {include}")
    return {
        "molecule_name": molecule_name, "itp": molecule_itp.name,
        "forcefield": forcefields[0], "atoms": atoms, "coords": coords,
        "atom_count": atom_count, "charge": charge,
        "mass_per_chain_da": mass,
        "source_pdb_sha256": source["chain_pdb_sha256"],
        "chain_gro_sha256": _sha256(species_dir / "chain.gro"),
    }


def pack_species(
    templates: list[dict[str, Any]], counts: list[int], output_gro: Path,
    *, box_nm: tuple[float, float, float] | None, box_height_nm: float,
    pbc_dimensions: str, seed: int = 42,
) -> dict[str, Any]:
    margin = DRY2D_INITIAL_PACKING_MARGIN_NM if pbc_dimensions == "xy" else 0.0
    usable_height = box_height_nm - 2 * margin
    if usable_height <= 0:
        raise ValueError("No usable z height for blend packing")
    atom_count = sum(len(template["atoms"]) * count for template, count in zip(templates, counts, strict=True))
    diameter = max(2 * float(np.linalg.norm(template["coords"] - template["coords"].mean(axis=0), axis=1).max())
                   for template in templates)
    minimum = DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM
    if box_nm is None:
        if pbc_dimensions != "xy":
            raise ValueError("bulk3d blends require --box-nm")
        side = math.ceil(max(
            math.sqrt(atom_count / (DEFAULT_INITIAL_PACKING_ATOM_DENSITY_NM3 * usable_height)),
            diameter + 2 * minimum,
        ) * 1000) / 1000
        box_nm = (side, side, box_height_nm)
    if len(box_nm) != 3 or any(value <= 0 for value in box_nm):
        raise ValueError("Invalid blend box")
    if abs(box_nm[2] - box_height_nm) > 1e-6:
        raise ValueError("--box-nm z must equal --box-height-nm")
    box = np.asarray(box_nm, dtype=float)
    volume = box[0] * box[1] * (box[2] - 2 * margin)
    load = atom_count / volume * 4 * math.pi * minimum**3 / 3
    if load > MAX_INITIAL_PACKING_EXCLUDED_VOLUME_LOAD:
        raise ValueError(f"Blend packing excluded-volume load {load:.3f} exceeds safety limit")
    rng = random.Random(seed)
    placed: list[np.ndarray] = []
    output_atoms: list[dict[str, Any]] = []
    residue_offset = 0
    trials: list[int] = []
    chain_index = 0
    for template, count in zip(templates, counts, strict=True):
        atoms = template["atoms"]
        center = template["coords"] - template["coords"].mean(axis=0)
        residue_count = len({int(atom["resid"]) for atom in atoms})
        for _ in range(count):
            existing = np.vstack(placed) if placed else np.empty((0, 3))
            tree = _periodic_overlap_tree(existing, box, pbc_dimensions=pbc_dimensions)
            for trial in range(1, DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN + 1):
                rotated = center @ _random_rotation_matrix(rng).T
                if pbc_dimensions == "xy":
                    low = margin - float(rotated[:, 2].min())
                    high = box[2] - margin - float(rotated[:, 2].max())
                    if low > high:
                        continue
                    shift = np.array([rng.random() * box[0], rng.random() * box[1], rng.uniform(low, high)])
                    candidate = rotated + shift
                    candidate[:, :2] %= box[:2]
                else:
                    candidate = (rotated + np.array([rng.random() * length for length in box])) % box
                candidate = np.round(candidate, 3)
                if not _tree_overlap(candidate, tree, minimum):
                    placed.append(candidate)
                    trials.append(trial)
                    break
            else:
                raise RuntimeError(f"Could not place blend chain {chain_index + 1}")
            for atom in atoms:
                output_atoms.append({
                    "resid": int(atom["resid"]) + residue_offset,
                    "resname": atom["resname"], "atomname": atom["atomname"],
                    "chain_index": chain_index,
                })
            residue_offset += residue_count
            chain_index += 1
    coordinates = np.vstack(placed)
    output_gro.parent.mkdir(parents=True, exist_ok=True)
    _write_gro(output_gro, output_atoms, coordinates, box)
    return {"atom_count": atom_count, "chain_count": chain_index,
            "box_nm": list(box_nm), "pbc_dimensions": pbc_dimensions,
            "z_wall_clearance_nm": margin, "trials_per_chain": trials,
            "minimum_interchain_distance_nm": minimum, "excluded_volume_load": load,
            "output_gro_sha256": _sha256(output_gro)}


def _finish_cleanup(
    audit: dict[str, Any], package_dir: Path, build_dir: Path,
    *, geometry_mode: str, box_height_nm: float, gmx: str,
    cleanup_options: dict[str, Any] | None, system_label: str,
) -> dict[str, Any]:
    from .cleanup_engine import CleanupContract, CleanupProfile, run_cleanup_profile

    pbc = "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
    cleanup = run_cleanup_profile(
        package_dir, source_gro=build_dir / "conf.gro",
        source_topology=build_dir / "topol.top", system=system_label,
        contract=CleanupContract(
            profile=CleanupProfile.NON_CROSSLINKED_FINAL,
            expected_component_count=sum(int(row["chains"]) for row in audit["species"]),
        ),
        gmx_executable=gmx, pbc_dimensions=pbc,
        target_box_height_nm=box_height_nm if pbc == "xy" else None,
        expected_counterion_count=0,
        **(cleanup_options or {}),
    )
    audit["cleanup"] = cleanup
    audit["accepted"] = bool(cleanup.get("accepted"))
    audit["completed_phase"] = "cleanup" if audit["accepted"] else "cleanup_failed"
    write_json(package_dir / "multispecies_blend_audit.json", audit)
    return audit


def run_blend_build(
    *, entries: list[list[str]], run_dir: Path, geometry_mode: str,
    box_nm: tuple[float, float, float] | None, box_height_nm: float,
    gmx: str, execute_cleanup: bool = False,
    cleanup_options: dict[str, Any] | None = None,
    system_label: str | None = None,
) -> dict[str, Any]:
    if len(entries) < 2:
        raise ValueError("--chain-type must be given at least twice for a blend")
    run_dir = run_dir.resolve()
    package_dir = run_dir / "package"
    build_dir = package_dir / "multispecies_blend"
    specifications = []
    for index, (package, count_text, cus_text) in enumerate(entries):
        count, cus = int(count_text), int(cus_text)
        if count < 1 or cus < 2:
            raise ValueError("Each chain type needs positive CHAINS and CUS >= 2")
        source, portable = resolve_build_package(
            package_dir=None if package.endswith(".cpgpkg") else package,
            chemistry_package=package if package.endswith(".cpgpkg") else None,
            extraction_root=run_dir / ".cpgpkg" / f"species_{index:02d}",
        )
        specifications.append({"package": source, "portable": portable,
                               "chains": count, "cus": cus,
                               "source_identity": _source_identity(source)})
    if len({str(item["package"]) for item in specifications}) != len(specifications):
        raise ValueError("Duplicate chemistry package in blend")
    identity = {
        "schema": "crosspargen_multispecies_blend_input_v1",
        "geometry_mode": geometry_mode,
        "box_nm": list(box_nm) if box_nm is not None else None,
        "box_height_nm": box_height_nm,
        "system_label": system_label or run_dir.name,
        "species": [{"chains": item["chains"], "cus": item["cus"],
                     "files": item["source_identity"]} for item in specifications],
    }
    identity_path = package_dir / "multispecies_blend_input.json"
    if identity_path.is_file() and read_json(identity_path) != identity:
        raise RuntimeError("stale_multispecies_blend_input: use a new run-dir for a changed blend")
    if not identity_path.is_file() and build_dir.exists() and any(build_dir.iterdir()):
        raise RuntimeError("untracked_multispecies_blend_output: refusing to overwrite existing files")
    write_json(identity_path, identity)
    build_dir.mkdir(parents=True, exist_ok=True)
    audit_path = package_dir / "multispecies_blend_audit.json"
    existing = read_json(audit_path) if audit_path.is_file() else {}
    tracked_bundle = existing.get("topology_bundle_sha256", {})
    bundle_compatible = bool(tracked_bundle) and all(
        (build_dir / relative).is_file()
        and _sha256(build_dir / relative) == digest
        for relative, digest in tracked_bundle.items()
    )
    assembled_compatible = (existing.get("grompp_returncode") == 0
            and (build_dir / "conf.gro").is_file()
            and (build_dir / "topol.top").is_file()
            and existing.get("structure_sha256") == _sha256(build_dir / "conf.gro")
            and existing.get("topology_sha256") == _sha256(build_dir / "topol.top")
            and bundle_compatible
            and (build_dir / "blend_preflight.tpr").is_file())
    if existing.get("grompp_returncode") == 0 and not assembled_compatible:
        raise RuntimeError("stale_multispecies_blend_output: audited topology or coordinates changed")
    if assembled_compatible:
        if execute_cleanup:
            return _finish_cleanup(
                existing, package_dir, build_dir, geometry_mode=geometry_mode,
                box_height_nm=box_height_nm, gmx=gmx, cleanup_options=cleanup_options,
                system_label=system_label or run_dir.name,
            )
        return {**existing, "reused_existing_completed_stage": True}
    from .dry2d_integrated import _copy_required_package

    prepared = []
    for index, item in enumerate(specifications):
        local_package = package_dir / "blend_species" / f"species_{index:02d}"
        _copy_required_package(item["package"], local_package, system=f"blend_{index}")
        species_dir = build_dir / "species" / f"species_{index:02d}"
        prepared.append(_prepare_chain_topology(local_package, species_dir,
                                                 item["cus"], gmx, index))
    mappings = merge_forcefields([row["forcefield"] for row in prepared], build_dir / "blend.ff")
    for index, (row, mapping) in enumerate(zip(prepared, mappings, strict=True)):
        if set(mapping) != _atomtypes(row["forcefield"] / "ffnonbonded.itp"):
            raise RuntimeError(f"Species {index} forcefield changed during blend assembly")
    pbc = "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
    packed = pack_species(prepared, [item["chains"] for item in specifications],
                          build_dir / "conf.gro", box_nm=box_nm,
                          box_height_nm=box_height_nm, pbc_dimensions=pbc)
    topology = build_dir / "topol.top"
    topology.write_text(
        '#include "blend.ff/forcefield.itp"\n' +
        "".join(f'#include "species/species_{index:02d}/{row["itp"]}"\n'
                for index, row in enumerate(prepared)) +
        "\n[ system ]\nCrossParGen non-crosslinked blend\n[ molecules ]\n" +
        "".join(f'{row["molecule_name"]} {specifications[index]["chains"]}\n'
                for index, row in enumerate(prepared)),
        encoding="utf-8",
    )
    mdp = build_dir / "blend_preflight.mdp"
    mdp.write_text(
        "integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\n"
        "coulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\n"
        "constraints = none\npbc = " + pbc + "\n" +
        ("periodic-molecules = yes\ne-wald-geometry = 3dc\nnwall = 2\n"
         "wall-atomtype = W W\nwall-type = 12-6\nwall-r-linpot = 0.2\n"
         if pbc == "xy" else ""),
        encoding="ascii",
    )
    if pbc == "xy":
        provision_gromacs_wall_contract(topology, mdp_paths=[mdp],
                                         audit_path=build_dir / "gromacs_wall_contract_audit.json",
                                         stage="multispecies_blend")
    command = [gmx, "grompp", "-f", mdp.name, "-c", "conf.gro", "-p",
               "topol.top", "-o", "blend_preflight.tpr"]
    result = subprocess.run(command, cwd=build_dir, capture_output=True, text=True)
    (build_dir / "grompp_preflight.log").write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode or not (build_dir / "blend_preflight.tpr").is_file():
        raise RuntimeError(f"Blend grompp preflight failed; see {build_dir / 'grompp_preflight.log'}")
    total_mass = sum(item["chains"] * row["mass_per_chain_da"]
                     for item, row in zip(specifications, prepared, strict=True))
    species_audit = [{"chains": item["chains"], "cus_per_chain": item["cus"],
                      "source_package": str(item["package"]),
                      "molecule_name": row["molecule_name"],
                      "atoms_per_chain": row["atom_count"],
                      "charge_per_chain": row["charge"],
                      "mass_per_chain_da": row["mass_per_chain_da"],
                      "species_mass_da": item["chains"] * row["mass_per_chain_da"],
                      "mass_fraction": item["chains"] * row["mass_per_chain_da"] / total_mass,
                      "source_pdb_sha256": row["source_pdb_sha256"],
                      "chain_gro_sha256": row["chain_gro_sha256"],
                      "forcefield_sha256": _sha256(row["forcefield"] / "forcefield.itp")}
                     for item, row in zip(specifications, prepared, strict=True)]
    audit: dict[str, Any] = {
        "created_at": utc_timestamp(), "phase": "multispecies_uncrosslinked_blend",
        "accepted": True, "completed_phase": "grompp_validated_unrelaxed_blend",
        "geometry_mode": geometry_mode, "species": species_audit,
        "system_label": system_label or run_dir.name,
        "total_mass_da": total_mass,
        "total_charge_e": sum(item["chains"] * row["charge"]
                              for item, row in zip(specifications, prepared, strict=True)),
        "packing": packed, "structure": str(build_dir / "conf.gro"),
        "structure_sha256": _sha256(build_dir / "conf.gro"),
        "topology": str(topology), "topology_sha256": _sha256(topology),
        "forcefield": str(build_dir / "blend.ff"),
        "grompp_returncode": result.returncode,
        "topology_bundle_sha256": {
            str(path.relative_to(build_dir)): _sha256(path)
            for path in sorted([*build_dir.glob("blend.ff/*.itp"),
                                *build_dir.glob("species/species_*/**/*.itp")])
        },
    }
    write_json(package_dir / "multispecies_blend_audit.json", audit)
    if execute_cleanup:
        return _finish_cleanup(
            audit, package_dir, build_dir, geometry_mode=geometry_mode,
            box_height_nm=box_height_nm, gmx=gmx, cleanup_options=cleanup_options,
            system_label=system_label or run_dir.name,
        )
    return audit
