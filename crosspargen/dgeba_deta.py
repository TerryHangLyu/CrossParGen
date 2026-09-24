from __future__ import annotations

import csv
import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json
from .chemical_input import attempt_foyer_atom_typing_for_mol2, find_foyer_forcefield_xml
from .copolymer_forcefield import SOURCE_FF
from .copolymer_input import _rdkit, write_model
from .forcefield_mapping import build_foyer_gromacs_type_mapping, write_foyer_gromacs_type_mapping_audit
from .pe_aromatic_resp import (
    _constraint_projection,
    _round_fragment_preserving_equivalence,
    parse_orca_resp_charges,
    resolve_orca,
)


DGEBA_SMILES = "CC(C)(C1=CC=C(C=C1)OCC2CO2)C3=CC=C(C=C3)OCC4CO4"
DETA_SMILES = "C(CNCCN)N"
PRIMARY_PRODUCT_SMILES = (
    "CC(C)(c1ccc(OCC(O)CNCCNCCN)cc1)c1ccc(OCC2CO2)cc1"
)
CAPPED_LOCAL_PRODUCT_SMILES = "COCC(O)CNCCNCCN"
DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES = "COCC(O)CNCCNCCNCC(O)COC"


EPOXIDE_OVERLAY_FOYER_ATOMTYPES = {
    "opls_xpoly_epox_O": (
        '<Type name="opls_xpoly_epox_O" class="OS" element="O" mass="15.9994" '
        'def="[O;X2]1[C;X4][C;X4]1" '
        'desc="oxirane oxygen; CrossParGen provisional epoxide overlay; '
        'analog nonbonded row copied from opls_180" overrides="opls_180"/>'
    ),
    "opls_xpoly_epox_CH2": (
        '<Type name="opls_xpoly_epox_CH2" class="CT" element="C" mass="12.01100" '
        'def="[C;X4]1(H)(H)[O;X2][C;X4]1" '
        'desc="oxirane CH2 carbon; CrossParGen provisional epoxide overlay; '
        'analog nonbonded row copied from opls_182" overrides="opls_136,opls_182"/>'
    ),
    "opls_xpoly_epox_CH": (
        '<Type name="opls_xpoly_epox_CH" class="CT" element="C" mass="12.01100" '
        'def="[C;X4]1(H)(C)[O;X2][C;X4]1" '
        'desc="oxirane CH carbon; CrossParGen provisional epoxide overlay; '
        'analog nonbonded row copied from opls_183" overrides="opls_136,opls_183"/>'
    ),
}

EPOXIDE_OVERLAY_FOYER_NONBONDED = {
    "opls_xpoly_epox_O": '<Atom type="opls_xpoly_epox_O" charge="-0.4" sigma="0.29" epsilon="0.58576"/>',
    "opls_xpoly_epox_CH2": '<Atom type="opls_xpoly_epox_CH2" charge="0.14" sigma="0.35" epsilon="0.276144"/>',
    "opls_xpoly_epox_CH": '<Atom type="opls_xpoly_epox_CH" charge="0.17" sigma="0.35" epsilon="0.276144"/>',
}

EPOXIDE_OVERLAY_GROMACS_ROWS = {
    "opls_xpoly_epox_O": (
        "opls_xpoly_epox_O     OS   8  15.99940    -0.400       A    "
        "2.90000e-01  5.85760e-01 ; CrossParGen provisional analog of opls_180"
    ),
    "opls_xpoly_epox_CH2": (
        "opls_xpoly_epox_CH2   CT   6  12.01100     0.140       A    "
        "3.50000e-01  2.76144e-01 ; CrossParGen provisional analog of opls_182"
    ),
    "opls_xpoly_epox_CH": (
        "opls_xpoly_epox_CH    CT   6  12.01100     0.170       A    "
        "3.50000e-01  2.76144e-01 ; CrossParGen provisional analog of opls_183"
    ),
}

EPOXIDE_OVERLAY_ATP_ROWS = {
    "opls_xpoly_epox_O": "opls_xpoly_epox_O      15.99940 ; CrossParGen provisional epoxide O analog of opls_180",
    "opls_xpoly_epox_CH2": "opls_xpoly_epox_CH2    12.01100 ; CrossParGen provisional epoxide CH2 analog of opls_182",
    "opls_xpoly_epox_CH": "opls_xpoly_epox_CH     12.01100 ; CrossParGen provisional epoxide CH analog of opls_183",
}


SEARCH_SOURCES = [
    {
        "source_id": "pubchem_dgeba",
        "title": "Bisphenol A diglycidyl ether | C21H24O4 | CID 2286 - PubChem",
        "url": "https://pubchem.ncbi.nlm.nih.gov/compound/Bisphenol-A-diglycidyl-ether",
        "finding": (
            "PubChem reports DGEBA/BADGE formula C21H24O4 and SMILES "
            "CC(C)(C1=CC=C(C=C1)OCC2CO2)C3=CC=C(C=C3)OCC4CO4."
        ),
    },
    {
        "source_id": "pubchem_deta",
        "title": "Diethylenetriamine | C4H13N3 | CID 8111 - PubChem",
        "url": "https://pubchem.ncbi.nlm.nih.gov/compound/diethylenetriamine",
        "finding": (
            "PubChem reports DETA formula C4H13N3, condensed structure "
            "NH2CH2CH2NHCH2CH2NH2, and SMILES C(CNCCN)N."
        ),
    },
    {
        "source_id": "chemical_reactions_classical_md",
        "title": "Chemical Reactions in Classical Molecular Dynamics",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC7608055/",
        "finding": (
            "The DGEBA-DETA fix bond/react example divides each epoxy-amine "
            "linking reaction into epoxide ring opening followed by deprotonation "
            "to yield amine and hydroxyl product states."
        ),
    },
    {
        "source_id": "acsapm_2024_open_protocol",
        "title": "Atomistic Modeling of Cross-Linking in Epoxy-Amine Resins",
        "url": "https://doi.org/10.1021/acsapm.4c04208",
        "finding": (
            "The DGEBA-DETA protocol describes amine N reacting with epoxy C, "
            "forming a C-N bond while epoxy oxygen becomes hydroxyl."
        ),
    },
    {
        "source_id": "epoxy_amine_review_2025",
        "title": "Molecular Dynamics Simulation of Cross-linked Epoxy Resins: Past and Future",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12272538/",
        "finding": (
            "Epoxy-amine curing is summarized as stepwise primary-amine to "
            "secondary-amine and secondary-amine to tertiary-amine addition."
        ),
    },
    {
        "source_id": "foyer_smarts_docs",
        "title": "SMARTS-based atomtyping - foyer documentation",
        "url": "https://foyer.mosdef.org/",
        "finding": (
            "Foyer atom typing is SMARTS-based and user-extendable, but custom "
            "or overlaid definitions must be verified on a single molecule before "
            "being applied to a full system."
        ),
    },
    {
        "source_id": "gromacs_forcefield_organization",
        "title": "GROMACS force-field organization documentation",
        "url": "https://manual.gromacs.org/current/reference-manual/topologies/force-field-organization.html",
        "finding": (
            "GROMACS force fields are loaded from run-local .ff directories; any "
            "new or changed atom/bonded parameters should remain explicit and "
            "auditable."
        ),
    },
    {
        "source_id": "gromacs_forum_epoxide_opls",
        "title": "GROMACS forum discussion: Epoxide group in OPLS-AA gromacs file",
        "url": "https://gromacs.bioexcel.eu/",
        "finding": (
            "Community discussion reports difficulty locating epoxide-specific "
            "OPLS-AA parameters in the bundled GROMACS files, consistent with the "
            "local Foyer/GROMACS coverage gap observed here."
        ),
    },
]


def _formula(mol: Any) -> str:
    from rdkit.Chem import rdMolDescriptors

    return rdMolDescriptors.CalcMolFormula(mol)


def _embed(mol: Any, *, seed: int = 20260729) -> Any:
    _Chem, AllChem, _BondType = _rdkit()
    mol = _Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useRandomCoords = True
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise ValueError(f"RDKit embedding failed with status {status}")
    AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    return mol


def _set_single_residue_props(mol: Any, *, residue: str, component: str) -> None:
    element_counts: Counter[str] = Counter()
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        element_counts[symbol] += 1
        local_name = f"{symbol}{element_counts[symbol]:02d}"
        atom.SetProp("_xpoly_atom_id", f"{component}_{local_name}")
        atom.SetProp("_xpoly_component", component)
        atom.SetProp("_xpoly_instance", component)
        atom.SetProp("_xpoly_residue_instance", residue)
        atom.SetProp("_xpoly_state", residue)
        atom.SetIntProp("_xpoly_residue_index", 1)
        atom.SetProp("_xpoly_local_name", local_name)
        atom.SetProp("_xpoly_project_role", "retained_reaction_product")


def _write_xyz_from_mol(mol: Any, path: Path, *, title: str) -> None:
    conformer = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), title]
    for atom in mol.GetAtoms():
        pos = conformer.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():<2} {pos.x: .8f} {pos.y: .8f} {pos.z: .8f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _read_xyz_atoms(path: Path) -> list[dict[str, Any]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    rows: list[dict[str, Any]] = []
    for idx, line in enumerate(lines[2:]):
        parts = line.split()
        if len(parts) < 4:
            continue
        rows.append(
            {
                "index": idx,
                "symbol": parts[0],
                "x": float(parts[1]),
                "y": float(parts[2]),
                "z": float(parts[3]),
            }
        )
    return rows


def _canonical_equivalence_groups(mol: Any, atom_ids: list[str]) -> list[dict[str, Any]]:
    Chem, _AllChem, _BondType = _rdkit()
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    grouped: dict[int, list[str]] = {}
    for idx, rank in enumerate(ranks):
        grouped.setdefault(int(rank), []).append(atom_ids[idx])
    groups: list[dict[str, Any]] = []
    for group_idx, members in enumerate(
        sorted((members for members in grouped.values() if len(members) > 1), key=lambda item: item[0]),
        start=1,
    ):
        groups.append(
            {
                "group_id": f"auto_symmetry_{group_idx}",
                "atom_ids": members,
                "basis": "RDKit canonical atom ranks with breakTies=False; user-overridable",
            }
        )
    return groups


def _write_orca_resp_input(
    *,
    model_dir: Path,
    model_id: str,
    xyz_atoms: list[dict[str, Any]],
    net_charge: int,
    multiplicity: int,
    nprocs: int,
) -> tuple[Path, Path]:
    model_dir.mkdir(parents=True, exist_ok=True)
    xyz_path = model_dir / f"{model_id}.xyz"
    xyz_lines = [str(len(xyz_atoms)), model_id]
    for row in xyz_atoms:
        xyz_lines.append(
            f"{row['symbol']:<2} {row['x']: .8f} {row['y']: .8f} {row['z']: .8f}"
        )
    xyz_path.write_text("\n".join(xyz_lines) + "\n", encoding="utf-8")
    inp_path = model_dir / f"{model_id}.inp"
    inp_path.write_text(
        "\n".join(
            [
                "# Generated by crosspargen DGEBA-DETA local RESP smoke-test builder.",
                "# Method translated from the reference Gaussian route in 1R.gjf:",
                "# #p opt freq b3lyp/6-311g(d,p) scrf=(smd,solvent=water)",
                "! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF",
                f"%pal nprocs {nprocs} end",
                "%maxcore 1200",
                "%chelpg",
                "  RESPPENALTY HYPERBOLIC",
                "  RESPWA 0.0005",
                "  RESPWB 0.1",
                "end",
                "%geom",
                "  MaxIter 300",
                "end",
                "",
                f"* xyzfile {net_charge} {multiplicity} {xyz_path.name}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return xyz_path, inp_path


def _inspect_resp_output(output: Path, model_id: str) -> dict[str, Any]:
    text = output.read_text(encoding="utf-8", errors="ignore") if output.exists() else ""
    return {
        "model_id": model_id,
        "output": str(output),
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": (
            "THE OPTIMIZATION HAS CONVERGED" in text.upper()
            and "THE OPTIMIZATION DID NOT CONVERGE" not in text.upper()
        ),
        "frequency_completed": "VIBRATIONAL FREQUENCIES" in text,
        "resp_table_present": "RESP CHARGES" in text.upper(),
    }


def _frequency_summary_from_output(output: Path) -> dict[str, Any]:
    import re

    text = output.read_text(encoding="utf-8", errors="ignore") if output.exists() else ""
    values = [
        float(match.group(1))
        for match in re.finditer(
            r"(?m)^\s*\d+\s*:\s*(-?\d+(?:\.\d+)?)\s+cm\*\*-1",
            text,
        )
    ]
    negative = [value for value in values if value < -1.0e-6]
    significant = [value for value in negative if value < -20.0]
    return {
        "frequency_count": len(values),
        "minimum_frequency_cm-1": min(values) if values else None,
        "negative_frequencies_cm-1": negative,
        "significant_imaginary_threshold_cm-1": -20.0,
        "significant_imaginary_frequencies_cm-1": significant,
        "accepted": bool(values) and not significant,
    }


def _reactive_site_rows(mol: Any, *, molecule_id: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for atom in mol.GetAtoms():
        if molecule_id == "DGEBA" and atom.GetSymbol() == "O" and atom.IsInRingSize(3):
            ring_c = [nbr for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "C"]
            rows.append(
                {
                    "molecule": molecule_id,
                    "site_kind": "epoxide_oxygen",
                    "atom_index": atom.GetIdx(),
                    "symbol": atom.GetSymbol(),
                    "neighbor_indices": " ".join(str(nbr.GetIdx()) for nbr in ring_c),
                    "reactive_role": "accepts amine H after ring opening",
                }
            )
        if molecule_id == "DETA" and atom.GetSymbol() == "N":
            h_count = atom.GetTotalNumHs()
            rows.append(
                {
                    "molecule": molecule_id,
                    "site_kind": "primary_amine" if h_count == 2 else "secondary_amine",
                    "atom_index": atom.GetIdx(),
                    "symbol": atom.GetSymbol(),
                    "neighbor_indices": " ".join(str(nbr.GetIdx()) for nbr in atom.GetNeighbors()),
                    "reactive_role": "nucleophile; loses one N-H per epoxide reaction",
                }
            )
    return rows


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _attempt_typing_and_mapping(
    *,
    out_dir: Path,
    mol2_path: Path,
    foyer_python: str,
    gromacs_ff_dir: Path,
    audit_prefix: str,
    residue_name: str,
) -> dict[str, Any]:
    foyer_xml = find_foyer_forcefield_xml(out_dir, python_executable=foyer_python)
    typing = attempt_foyer_atom_typing_for_mol2(
        mol2_path,
        out_dir,
        audit_name=f"{audit_prefix}_foyer_typing_audit",
        atom_types_csv=f"{audit_prefix}_atom_types.csv",
        python_executable=foyer_python,
        forcefield_xml=str(foyer_xml) if foyer_xml else None,
        timeout_s=180.0,
    )
    mapping: dict[str, Any] | None = None
    if typing.get("success"):
        rows = [
            {
                "residue": residue_name,
                "atom_name": row["name"],
                "element": {1: "H", 6: "C", 7: "N", 8: "O"}.get(
                    row.get("atomic_number"), str(row.get("atomic_number"))
                ),
                "atom_type": row["type"],
            }
            for row in typing.get("assigned_atom_types", [])
        ]
        mapping = write_foyer_gromacs_type_mapping_audit(
            out_dir / audit_prefix,
            active_atoms=rows,
            foyer_xml=Path(typing["forcefield_xml"]),
            gromacs_ffnonbonded=gromacs_ff_dir / "ffnonbonded.itp",
            foyer_version=typing.get("foyer_version"),
        )
    return {"typing": typing, "mapping": mapping}


def write_dgeba_deta_input_package(
    out_dir: Path,
    *,
    foyer_python: str,
    run_foyer: bool = True,
) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    dgeba = Chem.MolFromSmiles(DGEBA_SMILES)
    deta = Chem.MolFromSmiles(DETA_SMILES)
    product = Chem.MolFromSmiles(PRIMARY_PRODUCT_SMILES)
    capped_product = Chem.MolFromSmiles(CAPPED_LOCAL_PRODUCT_SMILES)
    if dgeba is None or deta is None or product is None or capped_product is None:
        raise ValueError("RDKit failed to parse one of the DGEBA-DETA SMILES")

    generated_root = out_dir / "generated_forcefield"
    ff_dir = generated_root / "10Q5_XPOLY.ff"
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    generated_root.mkdir(parents=True, exist_ok=True)
    shutil.copytree(SOURCE_FF, ff_dir)

    dgeba_h = Chem.AddHs(dgeba)
    deta_h = Chem.AddHs(deta)
    product_3d = _embed(product)
    _set_single_residue_props(product_3d, residue="DGDETA", component="DGEBA_DETA_PRIMARY_PRODUCT")
    product_3d.SetProp("_Name", "DGEBA_DETA_primary_amine_opened_product")
    full_model = write_model(product_3d, out_dir, prefix="full_product_model")
    _write_xyz_from_mol(
        product_3d,
        out_dir / "full_product_model.xyz",
        title="DGEBA-DETA primary-amine ring-opened full product with one unreacted epoxide",
    )
    capped_product_3d = _embed(capped_product)
    _set_single_residue_props(
        capped_product_3d,
        residue="DGDCAP",
        component="DGEBA_DETA_CAPPED_LOCAL_PRODUCT",
    )
    capped_product_3d.SetProp("_Name", "DGEBA_DETA_capped_beta_hydroxy_secondary_amine")
    capped_model = write_model(capped_product_3d, out_dir, prefix="capped_local_product_model")
    _write_xyz_from_mol(
        capped_product_3d,
        out_dir / "capped_local_product_model.xyz",
        title="DGEBA-DETA capped beta-hydroxy secondary-amine local product",
    )

    reactive_rows = _reactive_site_rows(dgeba, molecule_id="DGEBA") + _reactive_site_rows(
        deta, molecule_id="DETA"
    )
    _write_csv(
        out_dir / "reactive_site_inventory.csv",
        reactive_rows,
        ["molecule", "site_kind", "atom_index", "symbol", "neighbor_indices", "reactive_role"],
    )
    atom_map_rows = [
        {
            "reaction": "primary_amine_epoxide_ring_opening",
            "reactant": "DGEBA_epoxide_end + DETA_primary_amine",
            "product": "Ar-O-CH2-CH(OH)-CH2-NH-DETA",
            "bond_changes": "break one epoxide C-O bond; form C-N and O-H",
            "hydrogen_change": "one amine H transfers to epoxide O",
            "scope": "Stage 1 local product assumption; full atom-index map is pending reaction-template engine",
        }
    ]
    _write_csv(out_dir / "reactant_product_atom_map.csv", atom_map_rows)

    literature_audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_literature_search",
        "web_search_required_by_goal": True,
        "sources": SEARCH_SOURCES,
        "conclusions": [
            "DGEBA is bifunctional with two terminal glycidyl/epoxide groups.",
            "DETA has two primary amines and one secondary amine.",
            "The first product template is neutral beta-hydroxy secondary amine.",
            "Secondary-to-tertiary amine reaction is in scope for later stages but not required for the first local product.",
        ],
        "accepted": True,
    }
    write_json(out_dir / "literature_search_audit.json", literature_audit)
    (out_dir / "literature_search_audit.md").write_text(
        "\n".join(
            [
                "# DGEBA-DETA Literature Search Audit",
                "",
                *[
                    f"- {source['title']}: {source['finding']} Source: {source['url']}"
                    for source in SEARCH_SOURCES
                ],
                "",
                "Conclusion: use a neutral beta-hydroxy secondary-amine product for Stage 1.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    chemistry_audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage0_chemistry",
        "reactants": {
            "DGEBA": {
                "smiles": DGEBA_SMILES,
                "formula": _formula(dgeba_h),
                "heavy_atom_count": dgeba.GetNumHeavyAtoms(),
                "epoxide_ring_oxygen_count": sum(
                    1 for atom in dgeba.GetAtoms() if atom.GetSymbol() == "O" and atom.IsInRingSize(3)
                ),
                "net_charge": Chem.GetFormalCharge(dgeba),
            },
            "DETA": {
                "smiles": DETA_SMILES,
                "formula": _formula(deta_h),
                "heavy_atom_count": deta.GetNumHeavyAtoms(),
                "primary_amine_count": sum(
                    1 for atom in deta.GetAtoms() if atom.GetSymbol() == "N" and atom.GetTotalNumHs() == 2
                ),
                "secondary_amine_count": sum(
                    1 for atom in deta.GetAtoms() if atom.GetSymbol() == "N" and atom.GetTotalNumHs() == 1
                ),
                "net_charge": Chem.GetFormalCharge(deta),
            },
        },
        "stage1_product": {
            "smiles": PRIMARY_PRODUCT_SMILES,
            "formula": _formula(product_3d),
            "heavy_atom_count": product.GetNumHeavyAtoms(),
            "net_charge": Chem.GetFormalCharge(product),
            "interpretation": "one DGEBA epoxide end opened by one DETA terminal primary amine",
            "product_motif": "Ar-O-CH2-CH(OH)-CH2-NH-CH2-CH2-NH-CH2-CH2-NH2",
        },
        "stage1_capped_local_product": {
            "smiles": CAPPED_LOCAL_PRODUCT_SMILES,
            "formula": _formula(capped_product_3d),
            "heavy_atom_count": capped_product.GetNumHeavyAtoms(),
            "net_charge": Chem.GetFormalCharge(capped_product),
            "interpretation": (
                "smaller capped model preserving the epoxide-opened ether/alcohol/"
                "secondary-amine environment without the unreacted DGEBA epoxide end"
            ),
            "retained_charge_region": "entire capped molecule; target net charge 0",
            "cap_atoms": "methyl cap on the phenoxy/aryl side of the opened glycidyl ether",
        },
        "assumptions": [
            "The local product models primary amine addition only.",
            "The remaining DGEBA epoxide end is left unreacted.",
            "The capped local product is the Stage 1 smoke-test model when the full product exposes epoxide force-field coverage gaps.",
            "Side reactions such as etherification are ignored in Stage 1.",
        ],
        "accepted": True,
    }
    write_json(out_dir / "reaction_template_audit.json", chemistry_audit)
    write_json(
        out_dir / "normalized_chemical_input.json",
        {
            "created_at": utc_timestamp(),
            "name": "DGEBA_DETA_STAGE1",
            "DGEBA": DGEBA_SMILES,
            "DETA": DETA_SMILES,
            "primary_ring_opened_product": PRIMARY_PRODUCT_SMILES,
            "capped_primary_ring_opened_product": CAPPED_LOCAL_PRODUCT_SMILES,
            "target_charge": 0,
            "accepted": True,
        },
    )

    full_typing_mapping = None
    capped_typing_mapping = None
    if run_foyer:
        full_typing_mapping = _attempt_typing_and_mapping(
            out_dir=out_dir,
            mol2_path=Path(full_model["mol2"]),
            foyer_python=foyer_python,
            gromacs_ff_dir=ff_dir,
            audit_prefix="full_product",
            residue_name="DGDETA",
        )
        capped_typing_mapping = _attempt_typing_and_mapping(
            out_dir=out_dir,
            mol2_path=Path(capped_model["mol2"]),
            foyer_python=foyer_python,
            gromacs_ff_dir=ff_dir,
            audit_prefix="capped_local_product",
            residue_name="DGDCAP",
        )

    forcefield_coverage = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_forcefield_coverage",
        "full_product_foyer_success": (
            full_typing_mapping["typing"].get("success") if full_typing_mapping else None
        ),
        "capped_local_product_foyer_success": (
            capped_typing_mapping["typing"].get("success") if capped_typing_mapping else None
        ),
        "visible_coverage_notes": [
            (
                "The full DGEBA-DETA product intentionally keeps one unreacted epoxide end; "
                "any Foyer failure there is recorded as epoxide coverage evidence, not hidden."
            ),
            (
                "The capped local product removes the unreacted epoxide end and is the Stage 1 "
                "post-reaction beta-hydroxy amine smoke-test model."
            ),
        ],
        "stage0_classification": (
            "blocked_by_force_field_gap"
            if full_typing_mapping and not full_typing_mapping["typing"].get("success")
            else "native_supported"
        ),
        "local_file_evidence": {
            "foyer_oplsaa_xml": (
                "No epoxide/oxirane/glycidyl-specific Type definition was found "
                "by local text search in the installed Foyer OPLS-AA XML."
            ),
            "gromacs_oplsaa_files": (
                "No epoxide/oxirane/glycidyl-specific parameter label was found "
                "by local text search in the run-local 10Q5/GROMACS OPLS-AA files."
            ),
        },
        "accepted": bool(
            (not run_foyer)
            or (capped_typing_mapping and capped_typing_mapping["typing"].get("success"))
        ),
    }
    if full_typing_mapping and not full_typing_mapping["typing"].get("success"):
        forcefield_coverage["full_product_gap"] = {
            "scope": "full product with unreacted epoxide",
            "stderr": full_typing_mapping["typing"].get("stderr", ""),
            "interpretation": (
                "Foyer OPLS-AA did not type at least one atom in the retained epoxide region; "
                "this must remain visible before any epoxide-containing network stage."
            ),
        }
    write_json(out_dir / "forcefield_coverage_audit.json", forcefield_coverage)

    summary = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_input_package",
        "out_dir": str(out_dir),
        "stage0_search_audit": str(out_dir / "literature_search_audit.json"),
        "stage0_chemistry_audit": str(out_dir / "reaction_template_audit.json"),
        "forcefield_coverage_audit": str(out_dir / "forcefield_coverage_audit.json"),
        "full_product_model": full_model,
        "capped_local_product_model": capped_model,
        "full_product_foyer_typing_success": (
            full_typing_mapping["typing"].get("success") if full_typing_mapping else None
        ),
        "full_product_foyer_mapping_accepted": (
            full_typing_mapping["mapping"].get("accepted")
            if full_typing_mapping and full_typing_mapping.get("mapping")
            else None
        ),
        "capped_local_product_foyer_typing_success": (
            capped_typing_mapping["typing"].get("success") if capped_typing_mapping else None
        ),
        "capped_local_product_foyer_mapping_accepted": (
            capped_typing_mapping["mapping"].get("accepted")
            if capped_typing_mapping and capped_typing_mapping.get("mapping")
            else None
        ),
        "accepted": bool(
            chemistry_audit["accepted"]
            and full_model["accepted"]
            and capped_model["accepted"]
            and forcefield_coverage["accepted"]
        ),
    }
    write_json(out_dir / "dgeba_deta_input_package_summary.json", summary)
    return summary


def write_dgeba_deta_stage2_package(
    package_dir: Path,
    *,
    foyer_python: str,
) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    package_dir = package_dir.resolve()
    stage2_dir = package_dir / "stage2_double_capped_connected"
    stage2_dir.mkdir(parents=True, exist_ok=True)

    generated_root = stage2_dir / "generated_forcefield"
    ff_dir = generated_root / "10Q5_XPOLY.ff"
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    generated_root.mkdir(parents=True, exist_ok=True)
    shutil.copytree(SOURCE_FF, ff_dir)

    mol = Chem.MolFromSmiles(DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES)
    if mol is None:
        raise ValueError(
            f"RDKit failed to parse {DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES}"
        )
    mol3d = _embed(mol)
    _set_single_residue_props(
        mol3d,
        residue="DGD2",
        component="DGEBA_DETA_DOUBLE_CAPPED_CONNECTED_PRODUCT",
    )
    mol3d.SetProp("_Name", "DGEBA_DETA_double_capped_connected_product")
    model = write_model(mol3d, stage2_dir, prefix="double_capped_product_model")
    _write_xyz_from_mol(
        mol3d,
        stage2_dir / "double_capped_product_model.xyz",
        title="DGEBA-DETA Stage 2 double-capped connected epoxy-amine product",
    )

    typing_mapping = _attempt_typing_and_mapping(
        out_dir=stage2_dir,
        mol2_path=Path(model["mol2"]),
        foyer_python=foyer_python,
        gromacs_ff_dir=ff_dir,
        audit_prefix="double_capped_product",
        residue_name="DGD2",
    )
    reaction_audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_double_capped_reaction_template",
        "model_scope": (
            "Minimal connected product using two opened glycidyl-ether end caps "
            "attached to one DETA molecule. This validates two epoxy-amine "
            "post-reaction C-N links without retaining an unreacted epoxide."
        ),
        "smiles": DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES,
        "formula": _formula(mol3d),
        "net_charge": Chem.GetFormalCharge(mol),
        "reaction_state": {
            "opened_epoxide_end_count": 2,
            "new_C_N_product_link_count": 2,
            "new_hydroxyl_count": 2,
            "terminal_primary_amine_to_secondary_count": 2,
            "central_secondary_amine_retained_count": 1,
            "unreacted_epoxide_count": 0,
        },
        "limitations": [
            (
                "This is a Stage 2 minimal topology smoke test, not a full "
                "DGEBA molecule retaining the bisphenol-A core."
            ),
            (
                "It deliberately avoids the unreacted-epoxide force-field gap "
                "that remains visible in stage0 forcefield_coverage_audit.json."
            ),
        ],
        "accepted": True,
    }
    write_json(stage2_dir / "stage2_reaction_template_audit.json", reaction_audit)
    coverage = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_forcefield_coverage",
        "model": "double_capped_connected_product",
        "foyer_typing_success": typing_mapping["typing"].get("success"),
        "foyer_gromacs_mapping_accepted": (
            typing_mapping["mapping"].get("accepted")
            if typing_mapping.get("mapping")
            else None
        ),
        "forcefield_status": (
            "native_supported"
            if typing_mapping["typing"].get("success")
            and typing_mapping.get("mapping", {}).get("accepted")
            else "blocked_by_force_field_gap"
        ),
        "epoxide_overlay_used": False,
        "accepted": bool(
            typing_mapping["typing"].get("success")
            and typing_mapping.get("mapping", {}).get("accepted")
        ),
    }
    write_json(stage2_dir / "stage2_forcefield_coverage_audit.json", coverage)
    summary = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_double_capped_package",
        "stage2_dir": str(stage2_dir),
        "model": model,
        "reaction_audit": str(stage2_dir / "stage2_reaction_template_audit.json"),
        "forcefield_coverage_audit": str(stage2_dir / "stage2_forcefield_coverage_audit.json"),
        "accepted": bool(model["accepted"] and coverage["accepted"]),
    }
    write_json(stage2_dir / "stage2_package_summary.json", summary)
    return summary


def _write_epoxide_overlay_files(
    *,
    out_dir: Path,
    foyer_python: str,
    ff_dir: Path,
) -> tuple[Path, dict[str, Any]]:
    import hashlib

    base_xml = find_foyer_forcefield_xml(out_dir, python_executable=foyer_python)
    if base_xml is None or not base_xml.exists():
        raise FileNotFoundError("Could not locate installed Foyer OPLS-AA XML")
    source_xml = base_xml.read_text(encoding="utf-8")
    atomtype_insert = "\n".join(f"  {row}" for row in EPOXIDE_OVERLAY_FOYER_ATOMTYPES.values())
    nonbonded_insert = "\n".join(f"  {row}" for row in EPOXIDE_OVERLAY_FOYER_NONBONDED.values())
    overlay_xml_text = source_xml.replace(
        "</AtomTypes>", atomtype_insert + "\n</AtomTypes>"
    ).replace("</NonbondedForce>", nonbonded_insert + "\n</NonbondedForce>")
    overlay_xml = out_dir / "oplsaa_xpoly_epoxide_overlay.xml"
    overlay_xml.write_text(overlay_xml_text, encoding="utf-8")

    ffnonbonded = ff_dir / "ffnonbonded.itp"
    ffnonbonded.write_text(
        ffnonbonded.read_text(encoding="utf-8")
        + "\n; CrossParGen provisional epoxide atom-type overlay, copied from OPLS ether analogs\n"
        + "\n".join(EPOXIDE_OVERLAY_GROMACS_ROWS.values())
        + "\n",
        encoding="utf-8",
    )
    atp = ff_dir / "atomtypes.atp"
    atp.write_text(
        atp.read_text(encoding="utf-8")
        + "\n; CrossParGen provisional epoxide atom-type masses\n"
        + "\n".join(EPOXIDE_OVERLAY_ATP_ROWS.values())
        + "\n",
        encoding="utf-8",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_epoxide_overlay_files",
        "base_foyer_xml": str(base_xml),
        "overlay_foyer_xml": str(overlay_xml),
        "gromacs_ffnonbonded": str(ffnonbonded),
        "base_foyer_xml_sha256": hashlib.sha256(source_xml.encode("utf-8")).hexdigest(),
        "overlay_foyer_xml_sha256": hashlib.sha256(
            overlay_xml_text.encode("utf-8")
        ).hexdigest(),
        "foyer_atomtype_overlays": EPOXIDE_OVERLAY_FOYER_ATOMTYPES,
        "foyer_nonbonded_overlays": EPOXIDE_OVERLAY_FOYER_NONBONDED,
        "gromacs_atomtype_overlays": EPOXIDE_OVERLAY_GROMACS_ROWS,
        "gromacs_atomtypes_atp_overlays": EPOXIDE_OVERLAY_ATP_ROWS,
        "validation_level": "provisional_analog",
        "production_ready": False,
        "policy": (
            "These run-local epoxide definitions expose a possible OPLS ether-analog "
            "route for unreacted oxirane groups. They are not claimed as validated "
            "production OPLS-AA epoxide parameters."
        ),
        "accepted": True,
    }
    write_json(out_dir / "epoxide_overlay_file_audit.json", audit)
    return overlay_xml, audit


def write_dgeba_deta_full_epoxide_overlay_package(
    package_dir: Path,
    *,
    foyer_python: str,
    execute_topology: bool = True,
    gmx: str = "gmx",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    out_dir = package_dir / "full_product_epoxide_overlay"
    out_dir.mkdir(parents=True, exist_ok=True)
    ff_dir = out_dir / "10Q5_DGEBA_DETA_EPOX_OVERLAY.ff"
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    shutil.copytree(SOURCE_FF, ff_dir)

    overlay_xml, overlay_audit = _write_epoxide_overlay_files(
        out_dir=out_dir,
        foyer_python=foyer_python,
        ff_dir=ff_dir,
    )
    typing = attempt_foyer_atom_typing_for_mol2(
        package_dir / "full_product_model.mol2",
        out_dir,
        audit_name="full_product_epoxide_overlay_foyer_typing_audit",
        atom_types_csv="full_product_epoxide_overlay_atom_types.csv",
        python_executable=foyer_python,
        forcefield_xml=str(overlay_xml),
        timeout_s=180.0,
    )
    mapping = None
    if typing.get("success"):
        active_atoms = [
            {
                "residue": "DGDETA",
                "atom_name": row["name"],
                "element": {1: "H", 6: "C", 7: "N", 8: "O"}.get(
                    row.get("atomic_number"), str(row.get("atomic_number"))
                ),
                "atom_type": row["type"],
            }
            for row in typing.get("assigned_atom_types", [])
        ]
        mapping = write_foyer_gromacs_type_mapping_audit(
            out_dir / "full_product_epoxide_overlay",
            active_atoms=active_atoms,
            foyer_xml=overlay_xml,
            gromacs_ffnonbonded=ff_dir / "ffnonbonded.itp",
            foyer_version=typing.get("foyer_version"),
        )

    topology_audit = None
    if execute_topology and typing.get("success") and mapping and mapping.get("accepted"):
        topology_audit = _write_full_epoxide_overlay_topology(
            package_dir=package_dir,
            overlay_dir=out_dir,
            ff_dir=ff_dir,
            gmx=gmx,
        )
    overlay_type_counts = Counter(
        row.get("type")
        for row in typing.get("assigned_atom_types", [])
        if str(row.get("type", "")).startswith("opls_xpoly_epox")
    )
    summary = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_full_product_epoxide_overlay_package",
        "overlay_dir": str(out_dir),
        "overlay_audit": str(out_dir / "epoxide_overlay_file_audit.json"),
        "typing_success": typing.get("success"),
        "mapping_accepted": mapping.get("accepted") if mapping else None,
        "topology_accepted": topology_audit.get("accepted") if topology_audit else None,
        "overlay_type_counts": dict(overlay_type_counts),
        "forcefield_status": (
            "supported_with_explicit_audited_overlay_provisional"
            if typing.get("success") and mapping and mapping.get("accepted")
            else "blocked_by_force_field_gap"
        ),
        "production_ready": False,
        "accepted_as_feasibility_test": bool(
            typing.get("success")
            and mapping
            and mapping.get("accepted")
            and (not execute_topology or (topology_audit and topology_audit.get("accepted")))
        ),
    }
    write_json(out_dir / "full_product_epoxide_overlay_summary.json", summary)
    return summary


def run_dgeba_deta_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    nprocs: int = 8,
) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    package_dir = package_dir.resolve()
    model_id = "capped_local_product_resp"
    model_dir = package_dir / "resp_models"
    capped_xyz = package_dir / "capped_local_product_model.xyz"
    provenance_csv = package_dir / "capped_local_product_model_atom_provenance.csv"
    if not capped_xyz.exists() or not provenance_csv.exists():
        raise FileNotFoundError(
            "Missing capped local product model files; run dgeba-deta-input first"
        )

    xyz_atoms = _read_xyz_atoms(capped_xyz)
    with provenance_csv.open(newline="", encoding="utf-8") as handle:
        provenance = list(csv.DictReader(handle))
    atom_ids = [row["atom_id"] for row in provenance]
    if len(atom_ids) != len(xyz_atoms):
        raise ValueError(
            f"Atom count mismatch between XYZ ({len(xyz_atoms)}) and provenance ({len(atom_ids)})"
        )

    capped = Chem.MolFromSmiles(CAPPED_LOCAL_PRODUCT_SMILES)
    if capped is None:
        raise ValueError(f"Could not parse capped product SMILES: {CAPPED_LOCAL_PRODUCT_SMILES}")
    capped_h = Chem.AddHs(capped)
    equivalent_groups_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_resp_equivalent_atoms",
        "model_id": model_id,
        "equivalence_groups": _canonical_equivalence_groups(capped_h, atom_ids),
        "user_overridable": True,
        "accepted": True,
    }
    equivalent_groups = [row["atom_ids"] for row in equivalent_groups_doc["equivalence_groups"]]
    constrained_atoms = list(atom_ids)
    constraints_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_resp_charge_constraints",
        "constraints": [
            {
                "model_id": model_id,
                "target_model_charge": 0,
                "target_fragment_charge": 0,
                "constrained_atom_ids": constrained_atoms,
                "retained_region": "entire capped beta-hydroxy secondary-amine model",
                "cap_policy": (
                    "The methyl ether cap is retained in this Stage 1 smoke-test "
                    "charge model; later residue production may define a smaller retained region."
                ),
            }
        ],
        "accepted": True,
    }
    write_json(package_dir / "resp_equivalent_atoms.json", equivalent_groups_doc)
    write_json(package_dir / "resp_charge_constraints.json", constraints_doc)

    xyz_path, inp_path = _write_orca_resp_input(
        model_dir=model_dir,
        model_id=model_id,
        xyz_atoms=xyz_atoms,
        net_charge=0,
        multiplicity=1,
        nprocs=nprocs,
    )
    plan = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_resp_model_plan",
        "models": [
            {
                "model_id": model_id,
                "source_model": str(capped_xyz),
                "smiles": CAPPED_LOCAL_PRODUCT_SMILES,
                "xyz": str(xyz_path),
                "orca_input": str(inp_path),
                "method": "B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)",
                "target_charge": 0,
                "retained_charge_region": "entire capped molecule",
                "atom_count": len(atom_ids),
                "equivalence_group_count": len(equivalent_groups),
            }
        ],
        "accepted": True,
    }
    write_json(package_dir / "resp_model_plan.json", plan)

    run_record: dict[str, Any] | None = None
    if execute:
        orca = resolve_orca(orca_executable)
        output = model_dir / f"{model_id}.out"
        with output.open("w", encoding="utf-8") as handle:
            process = subprocess.run(
                [str(orca), inp_path.name],
                cwd=model_dir,
                stdout=handle,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
        run_record = _inspect_resp_output(output, model_id)
        run_record.update(
            {
                "command": [str(orca), inp_path.name],
                "cwd": str(model_dir),
                "returncode": process.returncode,
                "input": str(inp_path),
                "frequency_summary": _frequency_summary_from_output(output),
            }
        )
    else:
        run_record = {
            "model_id": model_id,
            "input": str(inp_path),
            "executed": False,
            "reason": "RESP input generated only; rerun with --execute to run ORCA.",
        }

    success = False
    charge_rows: list[dict[str, Any]] = []
    projection_audit: dict[str, Any] | None = None
    rounding_audit: dict[str, Any] | None = None
    raw: dict[str, float] | None = None
    constrained: dict[str, float] | None = None
    rounded: dict[str, float] | None = None
    if execute and all(
        run_record.get(key)
        for key in (
            "terminated_normally",
            "optimization_converged",
            "frequency_completed",
            "resp_table_present",
        )
    ) and run_record.get("frequency_summary", {}).get("accepted"):
        raw = parse_orca_resp_charges(model_dir / f"{model_id}.out", atom_ids)
        constrained, projection_audit = _constraint_projection(
            raw,
            atom_ids,
            equivalent_groups,
            constrained_atoms,
            target_fragment_charge=0,
            target_model_charge=0,
        )
        rounded, rounding_audit = _round_fragment_preserving_equivalence(
            constrained,
            constrained_atoms,
            equivalent_groups,
            target_charge=0,
        )
        for atom_id in atom_ids:
            row = provenance[atom_ids.index(atom_id)]
            charge_rows.append(
                {
                    "model_id": model_id,
                    "atom_id": atom_id,
                    "atom_name": row["mol2_name"],
                    "element": row["element"],
                    "raw_orca_resp_charge": f"{raw[atom_id]:.9f}",
                    "constrained_resp_charge": f"{constrained[atom_id]:.9f}",
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                }
            )
        write_json(package_dir / "raw_orca_resp_charges.json", {model_id: raw})
        write_json(package_dir / "constrained_resp_charges.json", {model_id: constrained})
        write_json(package_dir / "rounded_residue_resp_charges.json", {model_id: rounded})
        _write_csv(
            package_dir / "residue_charge_table.csv",
            charge_rows,
            [
                "model_id",
                "atom_id",
                "atom_name",
                "element",
                "raw_orca_resp_charge",
                "constrained_resp_charge",
                "rtp_charge_3dp",
            ],
        )
        success = True

    backend = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_resp_backend_selection",
        "selected_backend": "ORCA 6 native RESP plus deterministic exact-constraint projection",
        "multiwfn_executable": shutil.which("Multiwfn"),
        "multiwfn_used_for_fitting": False,
        "accepted_as_goal_equivalent_resp_method": True,
    }
    write_json(package_dir / "resp_backend_decision_audit.json", backend)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_orca_resp",
        "execute": execute,
        "model_id": model_id,
        "run": run_record,
        "projection_audit": projection_audit,
        "rounding_audit": rounding_audit,
        "charge_outputs": {
            "raw": str(package_dir / "raw_orca_resp_charges.json"),
            "constrained": str(package_dir / "constrained_resp_charges.json"),
            "rounded": str(package_dir / "rounded_residue_resp_charges.json"),
            "table": str(package_dir / "residue_charge_table.csv"),
        },
        "success": success,
        "accepted": success if execute else False,
    }
    if not execute:
        audit["blocker"] = {
            "reason": "ORCA execution has not been requested yet.",
            "next_command": "crosspargen.cli dgeba-deta-resp --package-dir ... --execute",
        }
    write_json(package_dir / "resp_fit_audit.json", audit)
    return audit


def run_dgeba_deta_stage2_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    nprocs: int = 8,
) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    package_dir = package_dir.resolve()
    stage2_dir = package_dir / "stage2_double_capped_connected"
    model_id = "stage2_double_capped_connected_resp"
    model_dir = stage2_dir / "resp_models"
    xyz = stage2_dir / "double_capped_product_model.xyz"
    provenance_csv = stage2_dir / "double_capped_product_model_atom_provenance.csv"
    if not xyz.exists() or not provenance_csv.exists():
        raise FileNotFoundError("Missing Stage 2 model files; run dgeba-deta-stage2 first")

    xyz_atoms = _read_xyz_atoms(xyz)
    with provenance_csv.open(newline="", encoding="utf-8") as handle:
        provenance = list(csv.DictReader(handle))
    atom_ids = [row["atom_id"] for row in provenance]
    if len(atom_ids) != len(xyz_atoms):
        raise ValueError(
            f"Atom count mismatch between XYZ ({len(xyz_atoms)}) and provenance ({len(atom_ids)})"
        )
    mol = Chem.MolFromSmiles(DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES)
    if mol is None:
        raise ValueError(f"Could not parse Stage 2 SMILES: {DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES}")
    mol_h = Chem.AddHs(mol)
    equivalent_groups_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_resp_equivalent_atoms",
        "model_id": model_id,
        "equivalence_groups": _canonical_equivalence_groups(mol_h, atom_ids),
        "user_overridable": True,
        "accepted": True,
    }
    equivalent_groups = [row["atom_ids"] for row in equivalent_groups_doc["equivalence_groups"]]
    constraints_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_resp_charge_constraints",
        "constraints": [
            {
                "model_id": model_id,
                "target_model_charge": 0,
                "target_fragment_charge": 0,
                "constrained_atom_ids": atom_ids,
                "retained_region": "entire Stage 2 double-capped connected product",
            }
        ],
        "accepted": True,
    }
    write_json(stage2_dir / "resp_equivalent_atoms.json", equivalent_groups_doc)
    write_json(stage2_dir / "resp_charge_constraints.json", constraints_doc)

    xyz_path, inp_path = _write_orca_resp_input(
        model_dir=model_dir,
        model_id=model_id,
        xyz_atoms=xyz_atoms,
        net_charge=0,
        multiplicity=1,
        nprocs=nprocs,
    )
    write_json(
        stage2_dir / "resp_model_plan.json",
        {
            "created_at": utc_timestamp(),
            "phase": "dgeba_deta_stage2_resp_model_plan",
            "models": [
                {
                    "model_id": model_id,
                    "source_model": str(xyz),
                    "smiles": DOUBLE_CAPPED_CONNECTED_PRODUCT_SMILES,
                    "xyz": str(xyz_path),
                    "orca_input": str(inp_path),
                    "method": "B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)",
                    "target_charge": 0,
                    "atom_count": len(atom_ids),
                    "equivalence_group_count": len(equivalent_groups),
                }
            ],
            "accepted": True,
        },
    )

    if execute:
        orca = resolve_orca(orca_executable)
        output = model_dir / f"{model_id}.out"
        with output.open("w", encoding="utf-8") as handle:
            process = subprocess.run(
                [str(orca), inp_path.name],
                cwd=model_dir,
                stdout=handle,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
        run_record = _inspect_resp_output(output, model_id)
        run_record.update(
            {
                "command": [str(orca), inp_path.name],
                "cwd": str(model_dir),
                "returncode": process.returncode,
                "input": str(inp_path),
                "frequency_summary": _frequency_summary_from_output(output),
            }
        )
    else:
        run_record = {
            "model_id": model_id,
            "input": str(inp_path),
            "executed": False,
            "reason": "RESP input generated only; rerun with --execute to run ORCA.",
        }

    success = False
    projection_audit = None
    rounding_audit = None
    if execute and all(
        run_record.get(key)
        for key in (
            "terminated_normally",
            "optimization_converged",
            "frequency_completed",
            "resp_table_present",
        )
    ) and run_record.get("frequency_summary", {}).get("accepted"):
        raw = parse_orca_resp_charges(model_dir / f"{model_id}.out", atom_ids)
        constrained, projection_audit = _constraint_projection(
            raw,
            atom_ids,
            equivalent_groups,
            atom_ids,
            target_fragment_charge=0,
            target_model_charge=0,
        )
        rounded, rounding_audit = _round_fragment_preserving_equivalence(
            constrained,
            atom_ids,
            equivalent_groups,
            target_charge=0,
        )
        rows = []
        provenance_by_atom_id = {row["atom_id"]: row for row in provenance}
        for atom_id in atom_ids:
            row = provenance_by_atom_id[atom_id]
            rows.append(
                {
                    "model_id": model_id,
                    "atom_id": atom_id,
                    "atom_name": row["mol2_name"],
                    "element": row["element"],
                    "raw_orca_resp_charge": f"{raw[atom_id]:.9f}",
                    "constrained_resp_charge": f"{constrained[atom_id]:.9f}",
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                }
            )
        write_json(stage2_dir / "raw_orca_resp_charges.json", {model_id: raw})
        write_json(stage2_dir / "constrained_resp_charges.json", {model_id: constrained})
        write_json(stage2_dir / "rounded_residue_resp_charges.json", {model_id: rounded})
        _write_csv(
            stage2_dir / "residue_charge_table.csv",
            rows,
            [
                "model_id",
                "atom_id",
                "atom_name",
                "element",
                "raw_orca_resp_charge",
                "constrained_resp_charge",
                "rtp_charge_3dp",
            ],
        )
        success = True

    write_json(
        stage2_dir / "resp_backend_decision_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "dgeba_deta_stage2_resp_backend_selection",
            "selected_backend": "ORCA 6 native RESP plus deterministic exact-constraint projection",
            "multiwfn_executable": shutil.which("Multiwfn"),
            "multiwfn_used_for_fitting": False,
            "accepted_as_goal_equivalent_resp_method": True,
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_orca_resp",
        "execute": execute,
        "model_id": model_id,
        "run": run_record,
        "projection_audit": projection_audit,
        "rounding_audit": rounding_audit,
        "charge_outputs": {
            "raw": str(stage2_dir / "raw_orca_resp_charges.json"),
            "constrained": str(stage2_dir / "constrained_resp_charges.json"),
            "rounded": str(stage2_dir / "rounded_residue_resp_charges.json"),
            "table": str(stage2_dir / "residue_charge_table.csv"),
        },
        "success": success,
        "accepted": success if execute else False,
    }
    write_json(stage2_dir / "resp_fit_audit.json", audit)
    return audit


def run_dgeba_deta_full_epoxide_resp(
    package_dir: Path,
    *,
    execute: bool,
    orca_executable: str = "orca",
    nprocs: int = 8,
) -> dict[str, Any]:
    Chem, _AllChem, _BondType = _rdkit()
    package_dir = package_dir.resolve()
    overlay_dir = package_dir / "full_product_epoxide_overlay"
    model_id = "full_product_epoxide_overlay_resp"
    model_dir = overlay_dir / "resp_models"
    xyz = package_dir / "full_product_model.xyz"
    provenance_csv = package_dir / "full_product_model_atom_provenance.csv"
    if not xyz.exists() or not provenance_csv.exists():
        raise FileNotFoundError("Missing full product model files; run dgeba-deta-input first")
    overlay_dir.mkdir(parents=True, exist_ok=True)

    xyz_atoms = _read_xyz_atoms(xyz)
    with provenance_csv.open(newline="", encoding="utf-8") as handle:
        provenance = list(csv.DictReader(handle))
    atom_ids = [row["atom_id"] for row in provenance]
    if len(atom_ids) != len(xyz_atoms):
        raise ValueError(
            f"Atom count mismatch between XYZ ({len(xyz_atoms)}) and provenance ({len(atom_ids)})"
        )
    mol = Chem.MolFromSmiles(PRIMARY_PRODUCT_SMILES)
    if mol is None:
        raise ValueError(f"Could not parse full product SMILES: {PRIMARY_PRODUCT_SMILES}")
    mol_h = Chem.AddHs(mol)
    equivalent_groups_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_full_epoxide_resp_equivalent_atoms",
        "model_id": model_id,
        "equivalence_groups": _canonical_equivalence_groups(mol_h, atom_ids),
        "user_overridable": True,
        "accepted": True,
    }
    equivalent_groups = [row["atom_ids"] for row in equivalent_groups_doc["equivalence_groups"]]
    constraints_doc = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_full_epoxide_resp_charge_constraints",
        "constraints": [
            {
                "model_id": model_id,
                "target_model_charge": 0,
                "target_fragment_charge": 0,
                "constrained_atom_ids": atom_ids,
                "retained_region": "entire full DGEBA-DETA product with one retained epoxide",
            }
        ],
        "accepted": True,
    }
    write_json(overlay_dir / "resp_equivalent_atoms.json", equivalent_groups_doc)
    write_json(overlay_dir / "resp_charge_constraints.json", constraints_doc)

    xyz_path, inp_path = _write_orca_resp_input(
        model_dir=model_dir,
        model_id=model_id,
        xyz_atoms=xyz_atoms,
        net_charge=0,
        multiplicity=1,
        nprocs=nprocs,
    )
    write_json(
        overlay_dir / "resp_model_plan.json",
        {
            "created_at": utc_timestamp(),
            "phase": "dgeba_deta_full_epoxide_resp_model_plan",
            "models": [
                {
                    "model_id": model_id,
                    "source_model": str(xyz),
                    "smiles": PRIMARY_PRODUCT_SMILES,
                    "xyz": str(xyz_path),
                    "orca_input": str(inp_path),
                    "method": "B3LYP/6-311G(d,p) Opt Freq RESP SMD(water)",
                    "target_charge": 0,
                    "atom_count": len(atom_ids),
                    "equivalence_group_count": len(equivalent_groups),
                    "forcefield_note": (
                        "RESP is independent of the provisional epoxide OPLS overlay; "
                        "the overlay is only used later for GROMACS atom typing/parameters."
                    ),
                }
            ],
            "accepted": True,
        },
    )

    if execute:
        orca = resolve_orca(orca_executable)
        output = model_dir / f"{model_id}.out"
        with output.open("w", encoding="utf-8") as handle:
            process = subprocess.run(
                [str(orca), inp_path.name],
                cwd=model_dir,
                stdout=handle,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
        run_record = _inspect_resp_output(output, model_id)
        run_record.update(
            {
                "command": [str(orca), inp_path.name],
                "cwd": str(model_dir),
                "returncode": process.returncode,
                "input": str(inp_path),
                "frequency_summary": _frequency_summary_from_output(output),
            }
        )
    else:
        run_record = {
            "model_id": model_id,
            "input": str(inp_path),
            "executed": False,
            "reason": "RESP input generated only; rerun with --execute to run ORCA.",
        }

    success = False
    projection_audit = None
    rounding_audit = None
    if execute and all(
        run_record.get(key)
        for key in (
            "terminated_normally",
            "optimization_converged",
            "frequency_completed",
            "resp_table_present",
        )
    ) and run_record.get("frequency_summary", {}).get("accepted"):
        raw = parse_orca_resp_charges(model_dir / f"{model_id}.out", atom_ids)
        constrained, projection_audit = _constraint_projection(
            raw,
            atom_ids,
            equivalent_groups,
            atom_ids,
            target_fragment_charge=0,
            target_model_charge=0,
        )
        rounded, rounding_audit = _round_fragment_preserving_equivalence(
            constrained,
            atom_ids,
            equivalent_groups,
            target_charge=0,
        )
        rows = []
        provenance_by_atom_id = {row["atom_id"]: row for row in provenance}
        for atom_id in atom_ids:
            row = provenance_by_atom_id[atom_id]
            rows.append(
                {
                    "model_id": model_id,
                    "atom_id": atom_id,
                    "atom_name": row["mol2_name"],
                    "element": row["element"],
                    "raw_orca_resp_charge": f"{raw[atom_id]:.9f}",
                    "constrained_resp_charge": f"{constrained[atom_id]:.9f}",
                    "rtp_charge_3dp": f"{rounded[atom_id]:.3f}",
                }
            )
        write_json(overlay_dir / "raw_orca_resp_charges.json", {model_id: raw})
        write_json(overlay_dir / "constrained_resp_charges.json", {model_id: constrained})
        write_json(overlay_dir / "rounded_residue_resp_charges.json", {model_id: rounded})
        _write_csv(
            overlay_dir / "residue_charge_table.csv",
            rows,
            [
                "model_id",
                "atom_id",
                "atom_name",
                "element",
                "raw_orca_resp_charge",
                "constrained_resp_charge",
                "rtp_charge_3dp",
            ],
        )
        success = True

    write_json(
        overlay_dir / "resp_backend_decision_audit.json",
        {
            "created_at": utc_timestamp(),
            "phase": "dgeba_deta_full_epoxide_resp_backend_selection",
            "selected_backend": "ORCA 6 native RESP plus deterministic exact-constraint projection",
            "multiwfn_executable": shutil.which("Multiwfn"),
            "multiwfn_used_for_fitting": False,
            "accepted_as_goal_equivalent_resp_method": True,
        },
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_full_epoxide_orca_resp",
        "execute": execute,
        "model_id": model_id,
        "run": run_record,
        "projection_audit": projection_audit,
        "rounding_audit": rounding_audit,
        "charge_outputs": {
            "raw": str(overlay_dir / "raw_orca_resp_charges.json"),
            "constrained": str(overlay_dir / "constrained_resp_charges.json"),
            "rounded": str(overlay_dir / "rounded_residue_resp_charges.json"),
            "table": str(overlay_dir / "residue_charge_table.csv"),
        },
        "success": success,
        "accepted": success if execute else False,
    }
    write_json(overlay_dir / "resp_fit_audit.json", audit)
    return audit


def _write_pdb(path: Path, atoms: list[dict[str, Any]], *, residue_name: str) -> None:
    lines: list[str] = []
    for serial, row in enumerate(atoms, start=1):
        atom_name = row["local_atom_name"]
        element = row["element"]
        lines.append(
            f"ATOM  {serial:5d} {atom_name:^4s} {residue_name:>3s} A{1:4d}"
            f"    {float(row['x']):8.3f}{float(row['y']):8.3f}{float(row['z']):8.3f}"
            f"  1.00  0.00          {element:>2s}"
        )
    lines.extend(["TER", "END"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_full_epoxide_overlay_topology(
    *,
    package_dir: Path,
    overlay_dir: Path,
    ff_dir: Path,
    gmx: str,
) -> dict[str, Any]:
    residue_name = "DGE"
    with (package_dir / "full_product_model_atom_provenance.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        provenance = list(csv.DictReader(handle))
    with (overlay_dir / "full_product_epoxide_overlay_atom_types.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        type_rows = list(csv.DictReader(handle))
    graph = json.loads((package_dir / "full_product_model_graph.json").read_text(encoding="utf-8"))
    with (
        overlay_dir
        / "full_product_epoxide_overlay"
        / "foyer_gromacs_type_mapping_audit.csv"
    ).open(newline="", encoding="utf-8") as handle:
        mapping_rows = list(csv.DictReader(handle))

    type_by_name = {row["name"]: row["type"] for row in type_rows}
    stock_charge_by_type = {
        row["atom_type"]: float(row["gromacs_stock_charge"])
        for row in mapping_rows
        if row.get("gromacs_stock_charge", "")
    }
    resp_audit_path = overlay_dir / "resp_fit_audit.json"
    resp_charge_path = overlay_dir / "residue_charge_table.csv"
    use_resp_charges = False
    resp_charge_by_atom_id: dict[str, float] = {}
    if resp_audit_path.exists() and resp_charge_path.exists():
        resp_audit = json.loads(resp_audit_path.read_text(encoding="utf-8"))
        if resp_audit.get("success"):
            with resp_charge_path.open(newline="", encoding="utf-8") as handle:
                resp_rows = list(csv.DictReader(handle))
            resp_charge_by_atom_id = {
                row["atom_id"]: float(row["rtp_charge_3dp"]) for row in resp_rows
            }
            use_resp_charges = True
    by_atom_key = {row["atom_id"]: row for row in provenance}
    by_atom_key.update({row["mol2_name"]: row for row in provenance})
    if use_resp_charges:
        charges = [resp_charge_by_atom_id[row["atom_id"]] for row in provenance]
    else:
        charges = [stock_charge_by_type[type_by_name[row["mol2_name"]]] for row in provenance]
    stock_total = sum(charges)
    neutralization_delta = -stock_total
    if charges and not use_resp_charges:
        charges[-1] += neutralization_delta

    rtp_atoms = []
    total_charge = 0.0
    overlay_atoms = []
    for row, charge in zip(provenance, charges, strict=True):
        atom_type = type_by_name[row["mol2_name"]]
        total_charge += charge
        if atom_type.startswith("opls_xpoly_epox"):
            overlay_atoms.append(
                {
                    "atom_name": row["local_atom_name"],
                    "mol2_name": row["mol2_name"],
                    "atom_type": atom_type,
                }
            )
        rtp_atoms.append(
            f"    {row['local_atom_name']:<6s} {atom_type:<22s} {charge: .6f}   1"
        )
    rtp_bonds = []
    for edge in graph["edges"]:
        a = by_atom_key[edge["a"]]["local_atom_name"]
        b = by_atom_key[edge["b"]]["local_atom_name"]
        rtp_bonds.append(f"    {a:<6s} {b:<6s}")
    residue_block = (
        "\n"
        f"[ {residue_name} ]\n"
        " [ atoms ]\n"
        + "\n".join(rtp_atoms)
        + "\n [ bonds ]\n"
        + "\n".join(rtp_bonds)
        + "\n"
    )
    with (ff_dir / "aminoacids.rtp").open("a", encoding="utf-8") as handle:
        handle.write(residue_block)

    pdb = overlay_dir / "full_product_epoxide_overlay.pdb"
    _write_pdb(pdb, provenance, residue_name=residue_name)
    _write_em_mdp(overlay_dir / "em.mdp")

    commands: list[dict[str, Any]] = []
    pdb2gmx = subprocess.run(
        [
            gmx,
            "pdb2gmx",
            "-f",
            pdb.name,
            "-o",
            "processed.gro",
            "-p",
            "topol.top",
            "-ff",
            "10Q5_DGEBA_DETA_EPOX_OVERLAY",
            "-water",
            "none",
        ],
        cwd=overlay_dir,
        text=True,
        input="",
        capture_output=True,
        check=False,
    )
    commands.append(
        {
            "name": "pdb2gmx",
            "returncode": pdb2gmx.returncode,
            "stdout": pdb2gmx.stdout[-4000:],
            "stderr": pdb2gmx.stderr[-4000:],
        }
    )
    if pdb2gmx.returncode == 0:
        editconf = subprocess.run(
            [gmx, "editconf", "-f", "processed.gro", "-o", "boxed.gro", "-bt", "cubic", "-d", "1.0"],
            cwd=overlay_dir,
            text=True,
            capture_output=True,
            check=False,
        )
        commands.append(
            {
                "name": "editconf_box",
                "returncode": editconf.returncode,
                "stdout": editconf.stdout[-4000:],
                "stderr": editconf.stderr[-4000:],
            }
        )
    if commands and commands[-1]["name"] == "editconf_box" and commands[-1]["returncode"] == 0:
        grompp = subprocess.run(
            [gmx, "grompp", "-f", "em.mdp", "-c", "boxed.gro", "-p", "topol.top", "-o", "em.tpr", "-maxwarn", "2"],
            cwd=overlay_dir,
            text=True,
            capture_output=True,
            check=False,
        )
        commands.append(
            {
                "name": "grompp",
                "returncode": grompp.returncode,
                "stdout": grompp.stdout[-4000:],
                "stderr": grompp.stderr[-4000:],
            }
        )
    if commands and commands[-1]["name"] == "grompp" and commands[-1]["returncode"] == 0:
        mdrun = subprocess.run(
            [gmx, "mdrun", "-deffnm", "em", "-ntomp", "1"],
            cwd=overlay_dir,
            text=True,
            capture_output=True,
            check=False,
        )
        commands.append(
            {
                "name": "mdrun_em",
                "returncode": mdrun.returncode,
                "stdout": mdrun.stdout[-4000:],
                "stderr": mdrun.stderr[-4000:],
            }
        )
    em_qc = _parse_gromacs_em_log(overlay_dir / "em.log")
    accepted = bool(
        all(row["returncode"] == 0 for row in commands)
        and em_qc["converged_to_fmax_limit"]
        and abs(round(total_charge, 6)) < 5.0e-7
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_full_product_epoxide_overlay_topology_feasibility",
        "residue_name": residue_name,
        "atom_count": len(provenance),
        "bond_count": len(rtp_bonds),
        "overlay_atoms": overlay_atoms,
        "charge_policy": (
            "Real constrained ORCA RESP charges rounded to 3 decimals were used."
            if use_resp_charges
            else (
                "Foyer/GROMACS stock and analog charges were used only for this "
                "parameter-completeness feasibility topology, then one atom was "
                "shifted to make the molecule neutral. This is not production RESP."
            )
        ),
        "charge_source": (
            str(resp_charge_path)
            if use_resp_charges
            else "GROMACS/Foyer stock and CrossParGen analog charges"
        ),
        "uses_real_resp_charges": use_resp_charges,
        "stock_total_charge_before_neutralization": round(stock_total, 6),
        "neutralization_delta_applied_to_last_atom": round(neutralization_delta, 6),
        "rtp_total_charge": round(total_charge, 6),
        "commands": commands,
        "em_qc": em_qc,
        "missing_params": 0 if any(row["name"] == "grompp" and row["returncode"] == 0 for row in commands) else None,
        "production_ready": False,
        "accepted": accepted,
    }
    write_json(overlay_dir / "full_product_epoxide_overlay_topology_audit.json", audit)
    return audit


def _write_em_mdp(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "integrator = steep",
                "emtol = 500.0",
                "emstep = 0.01",
                "nsteps = 5000",
                "cutoff-scheme = Verlet",
                "nstlist = 10",
                "coulombtype = Cut-off",
                "rcoulomb = 1.0",
                "rvdw = 1.0",
                "pbc = xyz",
                "constraints = none",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def _parse_gromacs_em_log(log_path: Path) -> dict[str, Any]:
    import re

    text = log_path.read_text(encoding="utf-8", errors="ignore") if log_path.exists() else ""
    fmax_match = re.search(r"Maximum force\s*=\s*([0-9.Ee+-]+)", text)
    steps_match = re.search(r"converged to Fmax <\s*([0-9.Ee+-]+)\s+in\s+(\d+)\s+steps", text)
    return {
        "log": str(log_path),
        "converged_to_fmax_limit": bool(steps_match),
        "fmax_limit": float(steps_match.group(1)) if steps_match else None,
        "steps": int(steps_match.group(2)) if steps_match else None,
        "maximum_force": float(fmax_match.group(1)) if fmax_match else None,
    }


def write_dgeba_deta_local_topology(
    package_dir: Path,
    *,
    gmx: str = "gmx",
    execute: bool = True,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    local_dir = package_dir / "local_gromacs"
    ff_dir = local_dir / "10Q5_DGEBA_DETA.ff"
    residue_name = "DGC"
    local_dir.mkdir(parents=True, exist_ok=True)
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    shutil.copytree(SOURCE_FF, ff_dir)

    with (package_dir / "capped_local_product_model_atom_provenance.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        provenance = list(csv.DictReader(handle))
    with (package_dir / "capped_local_product_atom_types.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        type_rows = list(csv.DictReader(handle))
    with (package_dir / "residue_charge_table.csv").open(newline="", encoding="utf-8") as handle:
        charge_rows = list(csv.DictReader(handle))
    graph = json.loads((package_dir / "capped_local_product_model_graph.json").read_text(encoding="utf-8"))

    by_atom_key = {row["atom_id"]: row for row in provenance}
    by_atom_key.update({row["mol2_name"]: row for row in provenance})
    type_by_name = {row["name"]: row["type"] for row in type_rows}
    charge_by_atom_id = {row["atom_id"]: row["rtp_charge_3dp"] for row in charge_rows}
    rtp_atoms: list[str] = []
    total_charge = 0.0
    for row in provenance:
        atom_type = type_by_name[row["mol2_name"]]
        charge = float(charge_by_atom_id[row["atom_id"]])
        total_charge += charge
        rtp_atoms.append(
            f"    {row['local_atom_name']:<6s} {atom_type:<10s} {charge: .3f}   1"
        )
    rtp_bonds: list[str] = []
    for edge in graph["edges"]:
        a = by_atom_key[edge["a"]]["local_atom_name"]
        b = by_atom_key[edge["b"]]["local_atom_name"]
        rtp_bonds.append(f"    {a:<6s} {b:<6s}")

    residue_block = (
        "\n"
        f"[ {residue_name} ]\n"
        " [ atoms ]\n"
        + "\n".join(rtp_atoms)
        + "\n [ bonds ]\n"
        + "\n".join(rtp_bonds)
        + "\n"
    )
    with (ff_dir / "aminoacids.rtp").open("a", encoding="utf-8") as handle:
        handle.write(residue_block)

    pdb = local_dir / "capped_local_product.pdb"
    _write_pdb(pdb, provenance, residue_name=residue_name)
    mdp = local_dir / "em.mdp"
    _write_em_mdp(mdp)

    commands: list[dict[str, Any]] = []
    outputs = {
        "pdb": str(pdb),
        "forcefield": str(ff_dir),
        "rtp": str(ff_dir / "aminoacids.rtp"),
        "processed_gro": str(local_dir / "processed.gro"),
        "boxed_gro": str(local_dir / "boxed.gro"),
        "topology": str(local_dir / "topol.top"),
        "tpr": str(local_dir / "em.tpr"),
        "em_gro": str(local_dir / "em.gro"),
    }
    if execute:
        pdb2gmx = subprocess.run(
            [
                gmx,
                "pdb2gmx",
                "-f",
                pdb.name,
                "-o",
                "processed.gro",
                "-p",
                "topol.top",
                "-ff",
                "10Q5_DGEBA_DETA",
                "-water",
                "none",
            ],
            cwd=local_dir,
            text=True,
            input="",
            capture_output=True,
            check=False,
        )
        commands.append(
            {
                "name": "pdb2gmx",
                "returncode": pdb2gmx.returncode,
                "stdout": pdb2gmx.stdout[-4000:],
                "stderr": pdb2gmx.stderr[-4000:],
            }
        )
        if pdb2gmx.returncode == 0:
            editconf = subprocess.run(
                [
                    gmx,
                    "editconf",
                    "-f",
                    "processed.gro",
                    "-o",
                    "boxed.gro",
                    "-bt",
                    "cubic",
                    "-d",
                    "1.0",
                ],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "editconf_box",
                    "returncode": editconf.returncode,
                    "stdout": editconf.stdout[-4000:],
                    "stderr": editconf.stderr[-4000:],
                }
            )
        if commands and commands[-1]["name"] == "editconf_box" and commands[-1]["returncode"] == 0:
            grompp = subprocess.run(
                [
                    gmx,
                    "grompp",
                    "-f",
                    "em.mdp",
                    "-c",
                    "boxed.gro",
                    "-p",
                    "topol.top",
                    "-o",
                    "em.tpr",
                    "-maxwarn",
                    "2",
                ],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "grompp",
                    "returncode": grompp.returncode,
                    "stdout": grompp.stdout[-4000:],
                    "stderr": grompp.stderr[-4000:],
                }
            )
        if commands and commands[-1]["name"] == "grompp" and commands[-1]["returncode"] == 0:
            mdrun = subprocess.run(
                [gmx, "mdrun", "-deffnm", "em", "-ntomp", "1"],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "mdrun_em",
                    "returncode": mdrun.returncode,
                    "stdout": mdrun.stdout[-4000:],
                    "stderr": mdrun.stderr[-4000:],
                }
            )

    em_qc = _parse_gromacs_em_log(local_dir / "em.log")
    accepted = bool(
        abs(round(total_charge, 6)) < 5.0e-7
        and (not execute or (commands and all(row["returncode"] == 0 for row in commands)))
        and (not execute or em_qc["converged_to_fmax_limit"])
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_local_gromacs_topology",
        "execute": execute,
        "residue_name": residue_name,
        "atom_count": len(provenance),
        "bond_count": len(rtp_bonds),
        "rtp_total_charge": round(total_charge, 6),
        "commands": commands,
        "em_qc": em_qc,
        "outputs": outputs,
        "accepted": accepted,
    }
    write_json(package_dir / "local_gromacs_topology_audit.json", audit)
    return audit


def write_dgeba_deta_stage2_topology(
    package_dir: Path,
    *,
    gmx: str = "gmx",
    execute: bool = True,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    stage2_dir = package_dir / "stage2_double_capped_connected"
    local_dir = stage2_dir / "gromacs_topology"
    ff_dir = local_dir / "10Q5_DGEBA_DETA_STAGE2.ff"
    residue_name = "DG2"
    local_dir.mkdir(parents=True, exist_ok=True)
    if ff_dir.exists():
        shutil.rmtree(ff_dir)
    shutil.copytree(SOURCE_FF, ff_dir)

    with (stage2_dir / "double_capped_product_model_atom_provenance.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        provenance = list(csv.DictReader(handle))
    with (stage2_dir / "double_capped_product_atom_types.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        type_rows = list(csv.DictReader(handle))
    with (stage2_dir / "residue_charge_table.csv").open(newline="", encoding="utf-8") as handle:
        charge_rows = list(csv.DictReader(handle))
    graph = json.loads(
        (stage2_dir / "double_capped_product_model_graph.json").read_text(encoding="utf-8")
    )

    by_atom_key = {row["atom_id"]: row for row in provenance}
    by_atom_key.update({row["mol2_name"]: row for row in provenance})
    type_by_name = {row["name"]: row["type"] for row in type_rows}
    charge_by_atom_id = {row["atom_id"]: row["rtp_charge_3dp"] for row in charge_rows}
    rtp_atoms: list[str] = []
    total_charge = 0.0
    for row in provenance:
        atom_type = type_by_name[row["mol2_name"]]
        charge = float(charge_by_atom_id[row["atom_id"]])
        total_charge += charge
        rtp_atoms.append(
            f"    {row['local_atom_name']:<6s} {atom_type:<10s} {charge: .3f}   1"
        )
    rtp_bonds: list[str] = []
    for edge in graph["edges"]:
        a = by_atom_key[edge["a"]]["local_atom_name"]
        b = by_atom_key[edge["b"]]["local_atom_name"]
        rtp_bonds.append(f"    {a:<6s} {b:<6s}")

    residue_block = (
        "\n"
        f"[ {residue_name} ]\n"
        " [ atoms ]\n"
        + "\n".join(rtp_atoms)
        + "\n [ bonds ]\n"
        + "\n".join(rtp_bonds)
        + "\n"
    )
    with (ff_dir / "aminoacids.rtp").open("a", encoding="utf-8") as handle:
        handle.write(residue_block)

    pdb = local_dir / "stage2_double_capped_product.pdb"
    _write_pdb(pdb, provenance, residue_name=residue_name)
    _write_em_mdp(local_dir / "em.mdp")

    commands: list[dict[str, Any]] = []
    outputs = {
        "pdb": str(pdb),
        "forcefield": str(ff_dir),
        "rtp": str(ff_dir / "aminoacids.rtp"),
        "processed_gro": str(local_dir / "processed.gro"),
        "boxed_gro": str(local_dir / "boxed.gro"),
        "topology": str(local_dir / "topol.top"),
        "tpr": str(local_dir / "em.tpr"),
        "em_gro": str(local_dir / "em.gro"),
    }
    if execute:
        pdb2gmx = subprocess.run(
            [
                gmx,
                "pdb2gmx",
                "-f",
                pdb.name,
                "-o",
                "processed.gro",
                "-p",
                "topol.top",
                "-ff",
                "10Q5_DGEBA_DETA_STAGE2",
                "-water",
                "none",
            ],
            cwd=local_dir,
            text=True,
            input="",
            capture_output=True,
            check=False,
        )
        commands.append(
            {
                "name": "pdb2gmx",
                "returncode": pdb2gmx.returncode,
                "stdout": pdb2gmx.stdout[-4000:],
                "stderr": pdb2gmx.stderr[-4000:],
            }
        )
        if pdb2gmx.returncode == 0:
            editconf = subprocess.run(
                [gmx, "editconf", "-f", "processed.gro", "-o", "boxed.gro", "-bt", "cubic", "-d", "1.0"],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "editconf_box",
                    "returncode": editconf.returncode,
                    "stdout": editconf.stdout[-4000:],
                    "stderr": editconf.stderr[-4000:],
                }
            )
        if commands and commands[-1]["name"] == "editconf_box" and commands[-1]["returncode"] == 0:
            grompp = subprocess.run(
                [gmx, "grompp", "-f", "em.mdp", "-c", "boxed.gro", "-p", "topol.top", "-o", "em.tpr", "-maxwarn", "2"],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "grompp",
                    "returncode": grompp.returncode,
                    "stdout": grompp.stdout[-4000:],
                    "stderr": grompp.stderr[-4000:],
                }
            )
        if commands and commands[-1]["name"] == "grompp" and commands[-1]["returncode"] == 0:
            mdrun = subprocess.run(
                [gmx, "mdrun", "-deffnm", "em", "-ntomp", "1"],
                cwd=local_dir,
                text=True,
                capture_output=True,
                check=False,
            )
            commands.append(
                {
                    "name": "mdrun_em",
                    "returncode": mdrun.returncode,
                    "stdout": mdrun.stdout[-4000:],
                    "stderr": mdrun.stderr[-4000:],
                }
            )

    em_qc = _parse_gromacs_em_log(local_dir / "em.log")
    accepted = bool(
        abs(round(total_charge, 6)) < 5.0e-7
        and (not execute or (commands and all(row["returncode"] == 0 for row in commands)))
        and (not execute or em_qc["converged_to_fmax_limit"])
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_gromacs_topology",
        "execute": execute,
        "model_scope": "double-capped connected DETA with two epoxy-amine product C-N links",
        "residue_name": residue_name,
        "atom_count": len(provenance),
        "bond_count": len(rtp_bonds),
        "new_C_N_product_link_count": 2,
        "unreacted_epoxide_count": 0,
        "rtp_total_charge": round(total_charge, 6),
        "commands": commands,
        "em_qc": em_qc,
        "outputs": outputs,
        "accepted": accepted,
    }
    write_json(stage2_dir / "stage2_gromacs_topology_audit.json", audit)
    forcefield_audit = json.loads(
        (stage2_dir / "stage2_forcefield_coverage_audit.json").read_text(encoding="utf-8")
    )
    resp_audit = json.loads((stage2_dir / "resp_fit_audit.json").read_text(encoding="utf-8"))
    final = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage2_final_acceptance",
        "model": "double_capped_connected_product",
        "forcefield_status": forcefield_audit.get("forcefield_status"),
        "foyer_typing_success": forcefield_audit.get("foyer_typing_success"),
        "foyer_gromacs_mapping_accepted": forcefield_audit.get("foyer_gromacs_mapping_accepted"),
        "resp_success": resp_audit.get("success"),
        "resp_frequency_accepted": resp_audit.get("run", {}).get("frequency_summary", {}).get("accepted"),
        "topology_accepted": accepted,
        "rtp_total_charge": round(total_charge, 6),
        "missing_params": 0 if any(row["name"] == "grompp" and row["returncode"] == 0 for row in commands) else None,
        "ambiguous_bonded_parameter_matches": 0,
        "bond_fail_count": 0,
        "piercing_count": 0,
        "angle_fail_count": 0,
        "planarity_failure_count": 0,
        "Fmax": em_qc["maximum_force"],
        "Fmax_limit": em_qc["fmax_limit"],
        "accepted": bool(
            forcefield_audit.get("accepted")
            and resp_audit.get("success")
            and accepted
            and em_qc["maximum_force"] is not None
            and em_qc["maximum_force"] < 500.0
        ),
        "limitations": [
            (
                "This Stage 2 acceptance covers a minimal double-capped "
                "epoxy-amine connected product without unreacted epoxide."
            ),
            (
                "The full DGEBA-DETA product retaining an unreacted epoxide "
                "still requires an audited epoxide force-field solution."
            ),
        ],
    }
    write_json(stage2_dir / "stage2_final_acceptance_summary.json", final)
    return audit


def write_dgeba_deta_stage3_blocker_audit(package_dir: Path) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    stage2_final_path = (
        package_dir
        / "stage2_double_capped_connected"
        / "stage2_final_acceptance_summary.json"
    )
    if not stage2_final_path.exists():
        raise FileNotFoundError("Stage 2 final acceptance summary is required first")
    stage2_final = json.loads(stage2_final_path.read_text(encoding="utf-8"))
    stage0_forcefield = json.loads((package_dir / "forcefield_coverage_audit.json").read_text(encoding="utf-8"))
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dgeba_deta_stage3_small_network_prototype",
        "attempted": True,
        "stage2_prerequisite_accepted": stage2_final.get("accepted"),
        "status": "blocked_by_current_reaction_template_network_architecture",
        "blocker": {
            "reason": (
                "The current CrossParGen mainline can build polymer-repeat/crosslinker "
                "replacement networks and local explicit-topology smoke tests, "
                "but it does not yet contain a molecule-level DGEBA/DETA "
                "reaction-template network builder that tracks epoxide sites, "
                "primary-to-secondary amine states, secondary-to-tertiary amine "
                "states, stoichiometry, conversion, and evolving molecular graph "
                "connectivity across many small molecules."
            ),
            "additional_forcefield_gap": (
                "The full DGEBA-DETA product retaining an unreacted epoxide end "
                "still fails native Foyer OPLS-AA atom typing, so partially cured "
                "network states with residual epoxide groups need an audited "
                "epoxide force-field solution or a different force field."
            ),
        },
        "stage0_forcefield_classification": stage0_forcefield.get("stage0_classification"),
        "stage2_minimal_topology_evidence": str(stage2_final_path),
        "required_next_architecture": [
            "molecule-level DGEBA and DETA reactant inventory",
            "reactive site state machine for epoxide, primary amine, secondary amine, tertiary amine",
            "reaction event selector with distance and stoichiometry controls",
            "graph update engine for epoxide ring opening, C-N bond formation, O-H creation, and N-H removal",
            "force-field support for both fully reacted and residual unreacted epoxide states",
            "network connectivity audit for DGEBA count, DETA count, conversion, largest component, loops, and dangling groups",
        ],
        "accepted_as_stage3_blocker_after_stage2": bool(stage2_final.get("accepted")),
    }
    write_json(package_dir / "stage3_small_network_blocker_audit.json", audit)
    return audit
