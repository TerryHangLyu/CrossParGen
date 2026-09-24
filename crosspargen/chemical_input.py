from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


PORT_TOKEN_RE = re.compile(r"\[\*(:\d+)?\]")

PE_SHORT_CRU = "[*]CC[*]"
PE_MAPPED_CRU = "[*:1]CC[*:2]"
PE_INTERNAL_MAPPED_SMARTS = "[#0:1]-[#6:3]-[#6:4]-[#0:2]"

DEFAULT_PE_CROSSLINK_FRAGMENT = "[*:2]CC([*:1])C([*:3])C[*:4]"
DEFAULT_PE_AROMATIC_BRANCHING_RESIDUE = "[*]C[*]C[*]"
MAPPED_PE_AROMATIC_BRANCHING_RESIDUE = "[*:1]C([*:2])C[*:3]"
DEFAULT_PE_AROMATIC_CROSSLINKER = "[*]c1ccc([*])ccc1"
SUGGESTED_PARA_PHENYLENE_CROSSLINKER = "[*:1]c1ccc([*:2])cc1"
FOUR_PORT_SEMANTICS = {
    1: "chain_A_previous_residue",
    2: "chain_A_next_residue",
    3: "chain_B_previous_residue",
    4: "chain_B_next_residue",
}

FOYER_OPENMM_COMPAT_CODE = r"""
import sys
try:
    import openmm.app as app
    import openmm.app.element as element
    import openmm.app.forcefield as forcefield
    import openmm.app.topology as topology
    from openmm.app import ForceField, Topology
    _orig_system_data = ForceField._SystemData
    class _CompatSystemData(_orig_system_data):
        def __init__(self, topology_obj=None):
            if topology_obj is None:
                topology_obj = Topology()
            super().__init__(topology_obj)
    ForceField._SystemData = _CompatSystemData
    sys.modules.setdefault('simtk.openmm.app', app)
    sys.modules.setdefault('simtk.openmm.app.element', element)
    sys.modules.setdefault('simtk.openmm.app.forcefield', forcefield)
    sys.modules.setdefault('simtk.openmm.app.topology', topology)
except Exception:
    pass
"""


def _parse_last_json_line(stdout: str) -> Any:
    """Return the last complete JSON value emitted by a subprocess.

    Recent Foyer releases may write logger messages to stdout before the
    machine-readable result. Keep those messages in the audit while parsing
    the final JSON line rather than requiring completely silent stdout.
    """
    for line in reversed(stdout.splitlines()):
        line = line.strip()
        if not line:
            continue
        try:
            return json.loads(line)
        except json.JSONDecodeError:
            continue
    raise ValueError("Subprocess stdout did not contain a complete JSON line.")


@dataclass(frozen=True)
class OligomerAtom:
    atom_id: str
    element: str
    residue_state: str
    residue_index: int
    atom_role: str
    original_cru_atom: str | None
    rtp_atom_name: str
    source: str


@dataclass(frozen=True)
class ModelAtom:
    atom_id: str
    element: str
    residue_state: str
    residue_index: int
    atom_role: str
    rtp_atom_name: str
    source: str


@dataclass(frozen=True)
class ModelBond:
    left: str
    right: str
    order: str
    source: str


def _replace_unmapped_ports_left_to_right(cru: str) -> str:
    index = 0

    def replace(match: re.Match[str]) -> str:
        nonlocal index
        index += 1
        if match.group(1):
            return match.group(0)
        return f"[*:{index}]"

    return PORT_TOKEN_RE.sub(replace, cru)


def normalize_two_port_cru(cru: str, *, polymer_name: str = "PE") -> dict[str, Any]:
    """Normalize a two-port CRU string into explicit port-map form.

    The first mainline implementation intentionally supports the PE smoke-test
    form from ``pe_foyer_crosslink_20260717``.  The API records the assumptions
    explicitly so broader CRU parsing can be added without changing downstream
    audit contracts.
    """
    ports = list(PORT_TOKEN_RE.finditer(cru))
    if len(ports) != 2:
        raise ValueError(f"Expected exactly two polymerization ports like [*] or [*:1], found {len(ports)} in {cru!r}")
    had_explicit_maps = all(match.group(1) for match in ports)
    normalized = _replace_unmapped_ports_left_to_right(cru)
    mapped_ports = [int(match.group(1)[1:]) for match in PORT_TOKEN_RE.finditer(normalized)]
    if sorted(mapped_ports) != [1, 2]:
        raise ValueError(f"Expected CRU port maps [1, 2], found {mapped_ports} in normalized CRU {normalized!r}")
    if normalized != PE_MAPPED_CRU:
        raise ValueError(
            "The current mainline chemical-input port supports the PE CRU "
            f"{PE_SHORT_CRU!r} / {PE_MAPPED_CRU!r}; got {cru!r} -> {normalized!r}."
        )
    warnings = []
    if not had_explicit_maps:
        warnings.append("Unmapped ports were assigned left-to-right: left [*] -> [*:1], right [*] -> [*:2].")
    warnings.append("This mainline port is intentionally restricted to PE-like [*]CC[*] before broader CRU parsing is added.")
    return {
        "input_cru": cru,
        "polymer_name": polymer_name,
        "normalized_cru": normalized,
        "input_had_explicit_port_maps": had_explicit_maps,
        "port_assignment_policy": "left_to_right_for_unmapped_ports",
        "port_semantics": {
            "1": {
                "role": "previous/head-side polymerization port",
                "connects_to": "previous repeat tail core atom C2",
            },
            "2": {
                "role": "next/tail-side polymerization port",
                "connects_to": "next repeat head core atom C1",
            },
        },
        "core_atoms": [
            {"label": "C1", "internal_map": 3, "description": "head-side PE backbone carbon"},
            {"label": "C2", "internal_map": 4, "description": "tail-side PE backbone carbon"},
        ],
        "internal_mapped_smarts": PE_INTERNAL_MAPPED_SMARTS,
        "warnings": warnings,
    }


def residue_state_plan_from_cru(
    cru_info: dict[str, Any],
    *,
    head_cap: str = "H",
    tail_cap: str = "H",
    resp_head_cap: str = "CH3",
    resp_tail_cap: str = "CH3",
) -> dict[str, Any]:
    polymer = cru_info["polymer_name"]
    states = [
        {
            "state": f"{polymer}_HEAD",
            "role": "head",
            "real_head_cap": head_cap,
            "real_tail_cap": None,
            "open_ports": [2],
            "closed_ports": [1],
            "core_atoms": ["C1", "C2"],
            "formula_view": f"{head_cap}-CH2-CH2-[*:2]",
        },
        {
            "state": f"{polymer}_REPEAT",
            "role": "repeat",
            "real_head_cap": None,
            "real_tail_cap": None,
            "open_ports": [1, 2],
            "closed_ports": [],
            "core_atoms": ["C1", "C2"],
            "formula_view": "[*:1]-CH2-CH2-[*:2]",
        },
        {
            "state": f"{polymer}_TAIL",
            "role": "tail",
            "real_head_cap": None,
            "real_tail_cap": tail_cap,
            "open_ports": [1],
            "closed_ports": [2],
            "core_atoms": ["C1", "C2"],
            "formula_view": f"[*:1]-CH2-CH2-{tail_cap}",
        },
    ]
    return {
        "created_at": utc_timestamp(),
        "polymer": polymer,
        "normalized_cru": cru_info["normalized_cru"],
        "real_chain_caps": {"head": head_cap, "tail": tail_cap},
        "resp_caps": {"head_side": resp_head_cap, "tail_side": resp_tail_cap},
        "residue_states": states,
        "typing_policy": {
            f"{polymer}_HEAD": "type atoms from the first repeat in a chemically complete HEAD-REPEAT-TAIL oligomer",
            f"{polymer}_REPEAT": "type atoms from the central repeat in a chemically complete HEAD-REPEAT-TAIL oligomer",
            f"{polymer}_TAIL": "type atoms from the last repeat in a chemically complete HEAD-REPEAT-TAIL oligomer",
        },
    }


def build_pe_head_repeat_tail_oligomer(polymer_name: str = "PE") -> tuple[list[OligomerAtom], list[tuple[str, str, str]]]:
    atoms: list[OligomerAtom] = []
    bonds: list[tuple[str, str, str]] = []
    carbon_ids: list[str] = []
    states = [(1, f"{polymer_name}_HEAD"), (2, f"{polymer_name}_REPEAT"), (3, f"{polymer_name}_TAIL")]
    for residue_index, state in states:
        for local_index, core_label in enumerate(["C1", "C2"], start=1):
            atom_id = f"R{residue_index}_{core_label}"
            carbon_ids.append(atom_id)
            atoms.append(
                OligomerAtom(
                    atom_id=atom_id,
                    element="C",
                    residue_state=state,
                    residue_index=residue_index,
                    atom_role="cru_core",
                    original_cru_atom=core_label,
                    rtp_atom_name=core_label,
                    source=f"CRU {PE_MAPPED_CRU}",
                )
            )
    for left, right in zip(carbon_ids, carbon_ids[1:]):
        bonds.append((left, right, "polymer_backbone"))

    degree = {atom.atom_id: 0 for atom in atoms}
    for left, right, _source in bonds:
        degree[left] += 1
        degree[right] += 1
    carbon_records = list(atoms)
    for atom in carbon_records:
        h_count = 4 - degree[atom.atom_id]
        for h_index in range(1, h_count + 1):
            h_id = f"{atom.atom_id}_H{h_index}"
            atoms.append(
                OligomerAtom(
                    atom_id=h_id,
                    element="H",
                    residue_state=atom.residue_state,
                    residue_index=atom.residue_index,
                    atom_role="explicit_hydrogen",
                    original_cru_atom=None,
                    rtp_atom_name=f"H{atom.rtp_atom_name}{h_index}",
                    source=f"hydrogen added to satisfy valence at {atom.atom_id}",
                )
            )
            bonds.append((atom.atom_id, h_id, "explicit_hydrogen"))
    return atoms, bonds


def write_oligomer_outputs(out_dir: Path, *, polymer_name: str = "PE") -> dict[str, Any]:
    atoms, bonds = build_pe_head_repeat_tail_oligomer(polymer_name)
    out_dir.mkdir(parents=True, exist_ok=True)
    provenance = out_dir / "oligomer_atom_provenance.csv"
    with provenance.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(atoms[0]).keys()))
        writer.writeheader()
        for atom in atoms:
            writer.writerow(asdict(atom))
    graph_json = out_dir / "oligomer_graph.json"
    write_json(
        graph_json,
        {
            "nodes": [asdict(atom) for atom in atoms],
            "edges": [{"a": a, "b": b, "source": source, "bond_order": 1} for a, b, source in bonds],
        },
    )
    mol2 = out_dir / "oligomer_for_atom_typing.mol2"
    write_simple_pe_oligomer_mol2(atoms, bonds, mol2)
    carbon_neighbors: dict[str, list[str]] = {atom.atom_id: [] for atom in atoms if atom.element == "C"}
    elements = {atom.atom_id: atom.element for atom in atoms}
    states = {atom.atom_id: atom.residue_state for atom in atoms}
    for left, right, _source in bonds:
        if left in carbon_neighbors and elements[right] == "C":
            carbon_neighbors[left].append(right)
        if right in carbon_neighbors and elements[left] == "C":
            carbon_neighbors[right].append(left)
    central = [atom.atom_id for atom in atoms if atom.residue_state == f"{polymer_name}_REPEAT" and atom.element == "C"]
    validation = {
        "created_at": utc_timestamp(),
        "oligomer": f"{polymer_name}_HEAD-{polymer_name}_REPEAT-{polymer_name}_TAIL",
        "chemical_formula": "n-hexane all-atom graph for PE head-repeat-tail atom-typing context",
        "atom_count": len(atoms),
        "bond_count": len(bonds),
        "central_residue_carbon_atoms": central,
        "central_residue_has_real_carbon_neighbors": all(
            any(states[nbr] != f"{polymer_name}_REPEAT" for nbr in carbon_neighbors[atom])
            for atom in central
        ),
        "dummy_atoms_present": any(atom.element == "*" for atom in atoms),
        "provenance": str(provenance),
        "graph_json": str(graph_json),
        "mol2": str(mol2),
        "accepted": len(atoms) == 20 and len(bonds) == 19,
    }
    write_json(out_dir / "oligomer_validation.json", validation)
    return validation


def write_simple_pe_oligomer_mol2(atoms: list[OligomerAtom], bonds: list[tuple[str, str, str]], path: Path) -> None:
    coordinates = {}
    carbon_index = 0
    for atom in atoms:
        if atom.element == "C":
            coordinates[atom.atom_id] = (carbon_index * 1.54, 0.0, 0.0)
            carbon_index += 1
    h_offsets = [(0.0, 1.0, 0.0), (0.0, -0.5, 0.87), (0.0, -0.5, -0.87)]
    h_seen: dict[str, int] = {}
    for atom in atoms:
        if atom.element != "H":
            continue
        parent = atom.atom_id.rsplit("_H", 1)[0]
        idx = h_seen.get(parent, 0)
        h_seen[parent] = idx + 1
        px, py, pz = coordinates[parent]
        ox, oy, oz = h_offsets[idx % len(h_offsets)]
        coordinates[atom.atom_id] = (px + ox, py + oy, pz + oz)

    atom_index = {atom.atom_id: idx for idx, atom in enumerate(atoms, start=1)}
    lines = [
        "@<TRIPOS>MOLECULE",
        "PE_HEAD_REPEAT_TAIL",
        f"{len(atoms)} {len(bonds)} 1 0 0",
        "SMALL",
        "USER_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for atom in atoms:
        idx = atom_index[atom.atom_id]
        x, y, z = coordinates[atom.atom_id]
        sybyl = "C.3" if atom.element == "C" else "H"
        lines.append(
            f"{idx:>7} {atom.atom_id:<12} {x:>10.4f} {y:>10.4f} {z:>10.4f} "
            f"{sybyl:<6} {atom.residue_index:>3} {atom.residue_state:<10} 0.0000"
        )
    lines.append("@<TRIPOS>BOND")
    for bond_idx, (left, right, _source) in enumerate(bonds, start=1):
        lines.append(f"{bond_idx:>6} {atom_index[left]:>5} {atom_index[right]:>5} 1")
    lines.extend(["@<TRIPOS>SUBSTRUCTURE", "     1 PE_HRT     1 TEMP 0 **** **** 0 ROOT"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def find_foyer_forcefield_xml(search_root: Path, *, python_executable: str = sys.executable) -> Path | None:
    code = (
        "import importlib.util, pathlib\n"
        "spec = importlib.util.find_spec('foyer')\n"
        "print(pathlib.Path(spec.origin).resolve().parent if spec and spec.origin else '')\n"
    )
    result = subprocess.run([python_executable, "-c", code], text=True, capture_output=True, timeout=30)
    roots: list[Path] = []
    if result.returncode == 0 and result.stdout.strip():
        roots.append(Path(result.stdout.strip()))
    roots.extend([search_root, search_root.parent])
    candidates: list[Path] = []
    for root in roots:
        if not root.exists():
            continue
        preferred = [
            root / "forcefields" / "xml" / "oplsaa.xml",
            root / "examples" / "files" / "oplsaa_alkane.xml",
        ]
        for path in preferred:
            if path.exists():
                return path
        try:
            candidates.extend(sorted(path for path in root.rglob("*.xml") if "opls" in path.name.lower()))
        except PermissionError:
            continue
    return candidates[0] if candidates else None


def write_foyer_blocker(out_dir: Path, audit: dict[str, Any]) -> None:
    blocker = audit.get("blocker") or {}
    lines = [
        "# Foyer Atom-Typing Blocker",
        "",
        f"- Created at: {utc_timestamp()}",
        f"- Foyer available: {audit.get('foyer_available')}",
        f"- Foyer version: {audit.get('foyer_version')}",
        f"- Force-field XML: {audit.get('forcefield_xml')}",
        f"- Input topology: {audit.get('input_topology')}",
        "",
        "## Reason",
        "",
        str(blocker.get("reason", "Unknown blocker.")),
        "",
        "## Next Action",
        "",
        str(blocker.get("next_action", "Provide a compatible Foyer installation and OPLS-AA XML.")),
    ]
    stderr = audit.get("stderr") or audit.get("import_check", {}).get("stderr")
    if stderr:
        lines.extend(["", "## Stderr Tail", "", f"```text\n{str(stderr)[-4000:]}\n```"])
    (out_dir / "foyer_blocker_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_residue_atom_types_placeholder(out_dir: Path, status: str) -> None:
    rows = []
    for state in ["PE_HEAD", "PE_REPEAT", "PE_TAIL"]:
        for atom_name in ["C1", "C2"]:
            rows.append(
                {
                    "residue_state": state,
                    "rtp_atom_name": atom_name,
                    "source_oligomer_atom": "",
                    "atom_type": "",
                    "typing_status": status,
                    "production_ready": False,
                }
            )
    with (out_dir / "residue_atom_types.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_residue_atom_types_from_foyer(out_dir: Path, assigned_atom_types: list[dict[str, Any]]) -> None:
    by_name = {str(row.get("name")): row for row in assigned_atom_types}
    residue_by_source = {
        "R1_C1": ("PE_HEAD", "C1"),
        "R1_C2": ("PE_HEAD", "C2"),
        "R2_C1": ("PE_REPEAT", "C1"),
        "R2_C2": ("PE_REPEAT", "C2"),
        "R3_C1": ("PE_TAIL", "C1"),
        "R3_C2": ("PE_TAIL", "C2"),
    }
    out_rows = []
    for source, (state, atom_name) in residue_by_source.items():
        row = by_name.get(source, {})
        out_rows.append(
            {
                "residue_state": state,
                "rtp_atom_name": atom_name,
                "source_oligomer_atom": source,
                "atom_type": row.get("type", ""),
                "typing_status": "foyer_assigned" if row.get("type") else "foyer_missing",
                "production_ready": False,
            }
        )
    with (out_dir / "residue_atom_types.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)


def attempt_foyer_atom_typing(
    out_dir: Path,
    *,
    python_executable: str = sys.executable,
    forcefield_xml: str | None = None,
    timeout_s: float = 120.0,
) -> dict[str, Any]:
    mol2 = (out_dir / "oligomer_for_atom_typing.mol2").resolve()
    import_code = FOYER_OPENMM_COMPAT_CODE + "\nimport foyer; print(getattr(foyer, '__version__', 'unknown'))\n"
    import_check = subprocess.run(
        [python_executable, "-c", import_code],
        text=True,
        capture_output=True,
        timeout=30,
    )
    audit: dict[str, Any] = {
        "created_at": utc_timestamp(),
        "phase": "foyer_atom_typing",
        "python_executable": python_executable,
        "foyer_available": import_check.returncode == 0,
        "foyer_version": import_check.stdout.strip() if import_check.returncode == 0 else None,
        "forcefield_xml": None,
        "input_topology": str(mol2),
        "import_check": {
            "command": [python_executable, "-c", "<openmm compatibility shim>; import foyer"],
            "returncode": import_check.returncode,
            "stdout": import_check.stdout.strip(),
            "stderr": import_check.stderr.strip(),
        },
        "attempted": False,
        "success": False,
        "assigned_atom_types": [],
        "blocker": None,
    }
    if not mol2.exists():
        audit["blocker"] = {
            "reason": "Missing oligomer_for_atom_typing.mol2.",
            "next_action": "Run chemical input package generation before Foyer atom typing.",
        }
        write_foyer_blocker(out_dir, audit)
        write_residue_atom_types_placeholder(out_dir, "oligomer_missing")
        write_json(out_dir / "foyer_typing_audit.json", audit)
        return audit
    if import_check.returncode != 0:
        audit["blocker"] = {
            "reason": "Foyer could not be imported in the selected Python environment.",
            "next_action": "Use --foyer-python pointing to an environment with foyer, parmed, and openmm installed.",
        }
        write_foyer_blocker(out_dir, audit)
        write_residue_atom_types_placeholder(out_dir, "foyer_unavailable")
        write_json(out_dir / "foyer_typing_audit.json", audit)
        return audit

    xml = Path(forcefield_xml).resolve() if forcefield_xml else find_foyer_forcefield_xml(out_dir, python_executable=python_executable)
    if xml is None or not xml.exists():
        audit["blocker"] = {
            "reason": "No OPLS-AA-compatible Foyer XML was found.",
            "next_action": "Provide --foyer-xml or install a Foyer package containing oplsaa.xml.",
        }
        write_foyer_blocker(out_dir, audit)
        write_residue_atom_types_placeholder(out_dir, "foyer_xml_missing")
        write_json(out_dir / "foyer_typing_audit.json", audit)
        return audit

    audit["forcefield_xml"] = str(xml)
    audit["attempted"] = True
    code = FOYER_OPENMM_COMPAT_CODE + f"""
import json
import parmed as pmd
from foyer import Forcefield
structure = pmd.load_file({str(mol2)!r}, structure=True)
ff = Forcefield(forcefield_files={str(xml)!r})
typed = ff.apply(
    structure,
    assert_bond_params=False,
    assert_angle_params=False,
    assert_dihedral_params=False,
    assert_improper_params=False,
)
rows = []
for atom in typed.atoms:
    rows.append({{"idx": atom.idx, "name": atom.name, "type": atom.type, "atomic_number": atom.atomic_number}})
print(json.dumps(rows))
"""
    result = subprocess.run(
        [python_executable, "-c", code],
        text=True,
        capture_output=True,
        cwd=out_dir,
        timeout=timeout_s,
    )
    audit["command"] = [python_executable, "-c", "<foyer apply script>"]
    audit["parameter_assertions_enabled"] = False
    audit["scope"] = "atom_type_assignment_only"
    audit["returncode"] = result.returncode
    audit["stdout"] = result.stdout[-4000:]
    audit["stderr"] = result.stderr[-4000:]
    if result.returncode == 0:
        try:
            rows = _parse_last_json_line(result.stdout)
            if not isinstance(rows, list):
                raise TypeError(f"Expected a JSON list of atom types, received {type(rows).__name__}.")
            audit["assigned_atom_types"] = rows
            write_residue_atom_types_from_foyer(out_dir, rows)
            residue_rows = list(csv.DictReader((out_dir / "residue_atom_types.csv").open(encoding="utf-8")))
            audit["success"] = all(row["atom_type"] for row in residue_rows)
            audit["residue_atom_types_csv"] = str(out_dir / "residue_atom_types.csv")
        except Exception as exc:
            audit["blocker"] = {
                "reason": "Foyer ran but assigned atom type parsing failed.",
                "error": repr(exc),
                "next_action": "Inspect foyer_typing_audit.json stdout/stderr.",
            }
    else:
        audit["blocker"] = {
            "reason": "Foyer atom typing command failed.",
            "next_action": "Inspect stderr and OPLS-AA XML SMARTS coverage.",
        }
    if not audit["success"]:
        write_foyer_blocker(out_dir, audit)
        write_residue_atom_types_placeholder(out_dir, "foyer_typing_failed")
    else:
        blocker = out_dir / "foyer_blocker_report.md"
        if blocker.exists():
            blocker.unlink()
    write_json(out_dir / "foyer_typing_audit.json", audit)
    return audit


def parse_four_port_crosslink_fragment(fragment: str) -> dict[str, Any]:
    ports = list(PORT_TOKEN_RE.finditer(fragment))
    maps = sorted(int(match.group(1)[1:]) for match in ports if match.group(1))
    if len(ports) != 4 or maps != [1, 2, 3, 4]:
        raise ValueError(f"Expected four mapped dummy ports [*:1]..[*:4], found maps {maps} in {fragment!r}")
    return {
        "created_at": utc_timestamp(),
        "input_fragment": fragment,
        "input_role": "already-reacted four-port replacement body",
        "dummy_port_maps": maps,
        "port_semantics": {str(k): v for k, v in FOUR_PORT_SEMANTICS.items()},
        "example_pe_direct_cc_fragment": fragment == DEFAULT_PE_CROSSLINK_FRAGMENT,
        "accepted": True,
    }


def normalize_three_port_branching_residue(branching: str) -> dict[str, Any]:
    ports = list(PORT_TOKEN_RE.finditer(branching))
    if len(ports) != 3:
        raise ValueError(f"Expected exactly three branching-residue ports, found {len(ports)} in {branching!r}")
    had_explicit_maps = all(match.group(1) for match in ports)
    if branching == DEFAULT_PE_AROMATIC_BRANCHING_RESIDUE:
        normalized = MAPPED_PE_AROMATIC_BRANCHING_RESIDUE
        shorthand_policy = (
            "recognized PE aromatic branching shorthand [*]C[*]C[*] as "
            "[*:1]C([*:2])C[*:3], where the middle [*] is a branch from the first carbon"
        )
    else:
        normalized = _replace_unmapped_ports_left_to_right(branching)
        shorthand_policy = "left_to_right_for_unmapped_ports"
    maps = [int(match.group(1)[1:]) for match in PORT_TOKEN_RE.finditer(normalized)]
    if sorted(maps) != [1, 2, 3]:
        raise ValueError(f"Expected branching port maps [1, 2, 3], found {maps} in {normalized!r}")
    if normalized != MAPPED_PE_AROMATIC_BRANCHING_RESIDUE:
        raise ValueError(
            "The first PE aromatic-crosslink mainline stage supports "
            f"{DEFAULT_PE_AROMATIC_BRANCHING_RESIDUE!r} / {MAPPED_PE_AROMATIC_BRANCHING_RESIDUE!r}; "
            f"got {branching!r} -> {normalized!r}."
        )
    warnings = []
    if not had_explicit_maps:
        warnings.append(
            "Unmapped branching ports were assigned left-to-right: "
            "port 1 previous/head-side chain connection, port 2 crosslinker attachment, "
            "port 3 next/tail-side chain connection."
        )
    if branching == DEFAULT_PE_AROMATIC_BRANCHING_RESIDUE:
        warnings.append(shorthand_policy)
    return {
        "created_at": utc_timestamp(),
        "input_branching_residue": branching,
        "normalized_branching_residue": normalized,
        "input_had_explicit_port_maps": had_explicit_maps,
        "port_assignment_policy": shorthand_policy,
        "port_semantics": {
            "1": "previous/head-side chain connection",
            "2": "crosslinker attachment",
            "3": "next/tail-side chain connection",
        },
        "core_atoms": [
            {"label": "B1", "description": "branching carbon bonded to previous residue, B2, and crosslinker"},
            {"label": "B2", "description": "tail-side branching-residue carbon bonded to next residue"},
        ],
        "warnings": warnings,
        "accepted": True,
    }


def _validate_crosslinker_with_rdkit(smiles: str) -> dict[str, Any]:
    audit: dict[str, Any] = {
        "rdkit_available": False,
        "parse_success": False,
        "canonical_smiles": None,
        "atom_count": None,
        "dummy_atom_count": None,
        "six_member_aromatic_ring_count": 0,
        "valid_para_phenylene_two_port": False,
        "error": None,
    }
    try:
        from rdkit import Chem
    except Exception as exc:  # pragma: no cover - depends on local environment
        audit["error"] = f"RDKit import failed: {exc!r}"
        return audit
    audit["rdkit_available"] = True
    try:
        from rdkit import rdBase

        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smiles, sanitize=True)
    except Exception as exc:
        mol = None
        audit["error"] = f"RDKit MolFromSmiles failed: {exc!r}"
    if mol is None:
        return audit
    audit["parse_success"] = True
    audit["canonical_smiles"] = Chem.MolToSmiles(mol)
    audit["atom_count"] = mol.GetNumAtoms()
    audit["dummy_atom_count"] = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0)
    six_aromatic = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6:
            continue
        if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
            six_aromatic.append(ring)
    audit["six_member_aromatic_ring_count"] = len(six_aromatic)
    audit["valid_para_phenylene_two_port"] = audit["dummy_atom_count"] == 2 and len(six_aromatic) == 1
    return audit


def normalize_two_port_aromatic_crosslinker(crosslinker: str, *, use_suggested_if_invalid: bool = False) -> dict[str, Any]:
    input_validation = _validate_crosslinker_with_rdkit(crosslinker)
    effective = crosslinker
    warnings: list[str] = []
    if not input_validation["valid_para_phenylene_two_port"]:
        warnings.append(
            "Input crosslinker did not validate as a two-port para-phenylene aromatic crosslinker. "
            f"Suggested mapped form: {SUGGESTED_PARA_PHENYLENE_CROSSLINKER}."
        )
        if use_suggested_if_invalid:
            effective = SUGGESTED_PARA_PHENYLENE_CROSSLINKER
            warnings.append("Using suggested crosslinker because --use-suggested-crosslinker was requested.")
        else:
            return {
                "created_at": utc_timestamp(),
                "input_crosslinker": crosslinker,
                "effective_crosslinker": None,
                "input_validation": input_validation,
                "effective_validation": None,
                "suggested_crosslinker": SUGGESTED_PARA_PHENYLENE_CROSSLINKER,
                "port_semantics": {
                    "1": "attachment to branching residue on chain A",
                    "2": "attachment to branching residue on chain B",
                },
                "warnings": warnings,
                "accepted": False,
            }
    effective = _replace_unmapped_ports_left_to_right(effective)
    ports = list(PORT_TOKEN_RE.finditer(effective))
    maps = [int(match.group(1)[1:]) for match in ports if match.group(1)]
    effective_validation = _validate_crosslinker_with_rdkit(effective)
    accepted = len(ports) == 2 and sorted(maps) == [1, 2] and effective_validation["valid_para_phenylene_two_port"]
    if not accepted:
        warnings.append(f"Effective crosslinker {effective!r} still failed two-port aromatic validation.")
    return {
        "created_at": utc_timestamp(),
        "input_crosslinker": crosslinker,
        "effective_crosslinker": effective if accepted else None,
        "input_validation": input_validation,
        "effective_validation": effective_validation,
        "suggested_crosslinker": SUGGESTED_PARA_PHENYLENE_CROSSLINKER,
        "port_assignment_policy": "left_to_right_for_unmapped_ports",
        "port_semantics": {
            "1": "attachment to branching residue on chain A",
            "2": "attachment to branching residue on chain B",
        },
        "warnings": warnings,
        "accepted": accepted,
    }


def _add_model_atom(
    atoms: list[ModelAtom],
    coordinates: dict[str, tuple[float, float, float]],
    *,
    atom_id: str,
    element: str,
    residue_state: str,
    residue_index: int,
    atom_role: str,
    rtp_atom_name: str,
    source: str,
    xyz: tuple[float, float, float],
) -> None:
    atoms.append(
        ModelAtom(
            atom_id=atom_id,
            element=element,
            residue_state=residue_state,
            residue_index=residue_index,
            atom_role=atom_role,
            rtp_atom_name=rtp_atom_name,
            source=source,
        )
    )
    coordinates[atom_id] = xyz


def _add_saturating_hydrogens(
    atoms: list[ModelAtom],
    bonds: list[ModelBond],
    coordinates: dict[str, tuple[float, float, float]],
    *,
    aromatic_atoms: set[str] | None = None,
) -> None:
    aromatic_atoms = aromatic_atoms or set()
    degree = {atom.atom_id: 0 for atom in atoms}
    for bond in bonds:
        degree[bond.left] += 1
        degree[bond.right] += 1
    base_atoms = list(atoms)
    h_offsets = [(0.0, 0.0, 1.08), (0.0, 1.02, 0.34), (0.0, -1.02, 0.34)]
    for atom in base_atoms:
        if atom.element != "C":
            continue
        target_valence = 3 if atom.atom_id in aromatic_atoms else 4
        h_count = max(0, target_valence - degree[atom.atom_id])
        for h_index in range(1, h_count + 1):
            h_id = f"{atom.atom_id}_H{h_index}"
            px, py, pz = coordinates[atom.atom_id]
            ox, oy, oz = h_offsets[(h_index - 1) % len(h_offsets)]
            _add_model_atom(
                atoms,
                coordinates,
                atom_id=h_id,
                element="H",
                residue_state=atom.residue_state,
                residue_index=atom.residue_index,
                atom_role="explicit_hydrogen",
                rtp_atom_name=f"H{atom.rtp_atom_name}{h_index}",
                source=f"hydrogen added to satisfy valence at {atom.atom_id}",
                xyz=(px + ox, py + oy, pz + oz),
            )
            bonds.append(ModelBond(atom.atom_id, h_id, "1", "explicit_hydrogen"))


def write_model_mol2(
    atoms: list[ModelAtom],
    bonds: list[ModelBond],
    coordinates: dict[str, tuple[float, float, float]],
    path: Path,
    *,
    molecule_name: str,
) -> None:
    atom_index = {atom.atom_id: idx for idx, atom in enumerate(atoms, start=1)}
    lines = [
        "@<TRIPOS>MOLECULE",
        molecule_name,
        f"{len(atoms)} {len(bonds)} 1 0 0",
        "SMALL",
        "USER_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for atom in atoms:
        idx = atom_index[atom.atom_id]
        x, y, z = coordinates[atom.atom_id]
        if atom.element == "C" and atom.atom_id.startswith("XL_C"):
            sybyl = "C.ar"
        elif atom.element == "C":
            sybyl = "C.3"
        else:
            sybyl = "H"
        # ParmEd's MOL2 reader guesses the element from the atom-name prefix.
        # Prefixing the provenance id prevents labels such as B_HEAD or A_TAIL
        # from being misread as boron or astatine during Foyer typing.
        mol2_name = f"{atom.element}_{atom.atom_id}"
        lines.append(
            f"{idx:>7} {mol2_name:<18} {x:>10.4f} {y:>10.4f} {z:>10.4f} "
            f"{sybyl:<6} {atom.residue_index:>3} {atom.residue_state:<12} 0.0000"
        )
    lines.append("@<TRIPOS>BOND")
    for bond_idx, bond in enumerate(bonds, start=1):
        lines.append(f"{bond_idx:>6} {atom_index[bond.left]:>5} {atom_index[bond.right]:>5} {bond.order}")
    lines.extend(["@<TRIPOS>SUBSTRUCTURE", f"     1 {molecule_name[:8]:<8} 1 TEMP 0 **** **** 0 ROOT"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_model_audits(
    out_dir: Path,
    *,
    prefix: str,
    molecule_name: str,
    atoms: list[ModelAtom],
    bonds: list[ModelBond],
    coordinates: dict[str, tuple[float, float, float]],
) -> dict[str, Any]:
    provenance_path = out_dir / f"{prefix}_atom_provenance.csv"
    with provenance_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(atoms[0]).keys()))
        writer.writeheader()
        for atom in atoms:
            writer.writerow(asdict(atom))
    graph_path = out_dir / f"{prefix}_graph.json"
    write_json(
        graph_path,
        {
            "nodes": [{**asdict(atom), "xyz": coordinates[atom.atom_id]} for atom in atoms],
            "edges": [asdict(bond) for bond in bonds],
        },
    )
    mol2_path = out_dir / f"{prefix}.mol2"
    write_model_mol2(atoms, bonds, coordinates, mol2_path, molecule_name=molecule_name)
    audit = {
        "created_at": utc_timestamp(),
        "model": molecule_name,
        "atom_count": len(atoms),
        "bond_count": len(bonds),
        "provenance_csv": str(provenance_path),
        "graph_json": str(graph_path),
        "mol2": str(mol2_path),
        "dummy_atoms_present": any(atom.element == "*" for atom in atoms),
        "accepted": len(atoms) > 0 and len(bonds) > 0,
    }
    return audit


def build_pe_aromatic_crosslinked_atom_typing_model(polymer_name: str = "PE") -> tuple[list[ModelAtom], list[ModelBond], dict[str, tuple[float, float, float]]]:
    atoms: list[ModelAtom] = []
    bonds: list[ModelBond] = []
    coordinates: dict[str, tuple[float, float, float]] = {}
    chain_specs = [
        ("A", 2.6, 1),
        ("B", -2.6, 4),
    ]
    for chain_label, y, residue_offset in chain_specs:
        chain_atoms = [
            ("HEAD_C1", f"{polymer_name}_HEAD", residue_offset, "C1", -4.62, "ordinary_starting_residue"),
            ("HEAD_C2", f"{polymer_name}_HEAD", residue_offset, "C2", -3.08, "ordinary_starting_residue"),
            ("BR_C1", f"{polymer_name}_BRANCH", residue_offset + 1, "B1", -1.54, "branching_residue_crosslink_attachment_carbon"),
            ("BR_C2", f"{polymer_name}_BRANCH", residue_offset + 1, "B2", 0.00, "branching_residue_tail_side_carbon"),
            ("TAIL_C1", f"{polymer_name}_TAIL", residue_offset + 2, "C1", 1.54, "ordinary_ending_residue"),
            ("TAIL_C2", f"{polymer_name}_TAIL", residue_offset + 2, "C2", 3.08, "ordinary_ending_residue"),
        ]
        prev_id = None
        for local_id, residue_state, residue_index, rtp_name, x, role in chain_atoms:
            atom_id = f"{chain_label}_{local_id}"
            _add_model_atom(
                atoms,
                coordinates,
                atom_id=atom_id,
                element="C",
                residue_state=residue_state,
                residue_index=residue_index,
                atom_role=role,
                rtp_atom_name=rtp_name,
                source=(
                    f"{MAPPED_PE_AROMATIC_BRANCHING_RESIDUE} for branching residue"
                    if "BR_" in local_id
                    else f"{PE_MAPPED_CRU} for neighboring residue context"
                ),
                xyz=(x, y, 0.0),
            )
            if prev_id is not None:
                bonds.append(ModelBond(prev_id, atom_id, "1", f"{chain_label} polymer backbone local context"))
            prev_id = atom_id

    ring_radius = 1.40
    ring_atoms: list[str] = []
    for idx in range(6):
        angle = math.pi / 2 + idx * math.pi / 3
        atom_id = f"XL_C{idx + 1}"
        ring_atoms.append(atom_id)
        _add_model_atom(
            atoms,
            coordinates,
            atom_id=atom_id,
            element="C",
            residue_state=f"{polymer_name}_XAR",
            residue_index=7,
            atom_role="para_phenylene_crosslinker_core",
            rtp_atom_name=f"X{idx + 1}",
            source=SUGGESTED_PARA_PHENYLENE_CROSSLINKER,
            xyz=(-1.54 + ring_radius * math.cos(angle), ring_radius * math.sin(angle), 0.0),
        )
    for left, right in zip(ring_atoms, ring_atoms[1:] + ring_atoms[:1]):
        bonds.append(ModelBond(left, right, "ar", "aromatic_para_phenylene_ring"))
    bonds.append(ModelBond("A_BR_C1", "XL_C1", "1", "crosslinker port 1 to chain A branching residue"))
    bonds.append(ModelBond("B_BR_C1", "XL_C4", "1", "crosslinker port 2 to chain B branching residue"))
    _add_saturating_hydrogens(atoms, bonds, coordinates, aromatic_atoms=set(ring_atoms))
    return atoms, bonds, coordinates


def write_pe_aromatic_model_outputs(out_dir: Path, *, polymer_name: str = "PE") -> dict[str, Any]:
    ordinary = write_oligomer_outputs(out_dir, polymer_name=polymer_name)
    atoms, bonds, coordinates = build_pe_aromatic_crosslinked_atom_typing_model(polymer_name)
    crosslinked = _write_model_audits(
        out_dir,
        prefix="crosslinked_atom_typing_model",
        molecule_name="PE_AROMATIC_CROSSLINK_TYPING_MODEL",
        atoms=atoms,
        bonds=bonds,
        coordinates=coordinates,
    )
    ordinary_audit = {
        "created_at": utc_timestamp(),
        "model": f"{polymer_name}_HEAD-{polymer_name}_REPEAT-{polymer_name}_TAIL",
        "mol2": str(out_dir / "oligomer_for_atom_typing.mol2"),
        "provenance_csv": str(out_dir / "oligomer_atom_provenance.csv"),
        "graph_json": str(out_dir / "oligomer_graph.json"),
        "validation_json": str(out_dir / "oligomer_validation.json"),
        "accepted": ordinary["accepted"],
    }
    write_json(out_dir / "ordinary_atom_typing_model_audit.json", ordinary_audit)
    write_json(out_dir / "crosslinked_atom_typing_model_audit.json", crosslinked)
    return {"ordinary": ordinary_audit, "crosslinked": crosslinked}


def attempt_foyer_atom_typing_for_mol2(
    mol2: Path,
    out_dir: Path,
    *,
    audit_name: str,
    atom_types_csv: str,
    python_executable: str = sys.executable,
    forcefield_xml: str | None = None,
    timeout_s: float = 120.0,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    import_code = FOYER_OPENMM_COMPAT_CODE + "\nimport foyer; print(getattr(foyer, '__version__', 'unknown'))\n"
    import_check = subprocess.run([python_executable, "-c", import_code], text=True, capture_output=True, timeout=30)
    audit: dict[str, Any] = {
        "created_at": utc_timestamp(),
        "phase": audit_name,
        "python_executable": python_executable,
        "foyer_available": import_check.returncode == 0,
        "foyer_version": import_check.stdout.strip() if import_check.returncode == 0 else None,
        "forcefield_xml": None,
        "input_topology": str(mol2),
        "attempted": False,
        "success": False,
        "assigned_atom_types": [],
        "blocker": None,
        "import_check": {
            "returncode": import_check.returncode,
            "stdout": import_check.stdout.strip(),
            "stderr": import_check.stderr.strip(),
        },
    }
    if import_check.returncode != 0:
        audit["blocker"] = {"reason": "Foyer import failed in selected Python environment."}
        write_json(out_dir / f"{audit_name}.json", audit)
        return audit
    xml = Path(forcefield_xml).resolve() if forcefield_xml else find_foyer_forcefield_xml(out_dir, python_executable=python_executable)
    if xml is None or not xml.exists():
        audit["blocker"] = {"reason": "No OPLS-AA-compatible Foyer XML was found."}
        write_json(out_dir / f"{audit_name}.json", audit)
        return audit
    audit["forcefield_xml"] = str(xml)
    audit["attempted"] = True
    code = FOYER_OPENMM_COMPAT_CODE + f"""
import json
import parmed as pmd
from foyer import Forcefield
structure = pmd.load_file({str(mol2.resolve())!r}, structure=True)
ff = Forcefield(forcefield_files={str(xml)!r})
typed = ff.apply(
    structure,
    assert_bond_params=False,
    assert_angle_params=False,
    assert_dihedral_params=False,
    assert_improper_params=False,
)
rows = []
for atom in typed.atoms:
    rows.append({{"idx": atom.idx, "name": atom.name, "type": atom.type, "atomic_number": atom.atomic_number}})
print(json.dumps(rows))
"""
    result = subprocess.run([python_executable, "-c", code], text=True, capture_output=True, cwd=out_dir, timeout=timeout_s)
    audit["command"] = [python_executable, "-c", "<foyer apply script>"]
    audit["parameter_assertions_enabled"] = False
    audit["scope"] = "atom_type_assignment_only"
    audit["returncode"] = result.returncode
    audit["stdout"] = result.stdout[-4000:]
    audit["stderr"] = result.stderr[-4000:]
    if result.returncode == 0:
        try:
            rows = _parse_last_json_line(result.stdout)
            if not isinstance(rows, list):
                raise TypeError(f"Expected a JSON list of atom types, received {type(rows).__name__}.")
            audit["assigned_atom_types"] = rows
            audit["success"] = all(row.get("type") for row in rows)
            with (out_dir / atom_types_csv).open("w", newline="", encoding="utf-8") as handle:
                fieldnames = ["idx", "name", "type", "atomic_number", "typing_status", "production_ready"]
                writer = csv.DictWriter(handle, fieldnames=fieldnames)
                writer.writeheader()
                for row in rows:
                    writer.writerow(
                        {
                            "idx": row.get("idx"),
                            "name": row.get("name"),
                            "type": row.get("type", ""),
                            "atomic_number": row.get("atomic_number"),
                            "typing_status": "foyer_assigned" if row.get("type") else "foyer_missing",
                            "production_ready": False,
                        }
                    )
            audit["atom_types_csv"] = str(out_dir / atom_types_csv)
        except Exception as exc:
            audit["blocker"] = {"reason": "Foyer ran but output parsing failed.", "error": repr(exc)}
    else:
        audit["blocker"] = {"reason": "Foyer atom typing command failed."}
        diagnostic_code = FOYER_OPENMM_COMPAT_CODE + f"""
import json
import parmed as pmd
from foyer import Forcefield
from foyer.atomtyper import (
    AtomTypingRulesProvider,
    TopologyGraph,
    _iterate_rules,
    _load_rules,
)
structure = pmd.load_file({str(mol2.resolve())!r}, structure=True)
ff = Forcefield(forcefield_files={str(xml)!r})
topology_graph = TopologyGraph.from_parmed(structure)
provider = AtomTypingRulesProvider.from_foyer_forcefield(ff)
typemap = {{
    atom_index: {{'whitelist': set(), 'blacklist': set(), 'atomtype': None}}
    for atom_index in topology_graph.atoms(data=False)
}}
rules = _load_rules(provider, typemap)
_iterate_rules(rules, topology_graph, typemap, max_iter=10)
assigned = []
unresolved = []
for atom in structure.atoms:
    entry = typemap[atom.idx]
    active = sorted(entry['whitelist'] - entry['blacklist'])
    row = {{'idx': atom.idx, 'name': atom.name, 'atomic_number': atom.atomic_number}}
    if len(active) == 1:
        row['type'] = active[0]
        assigned.append(row)
    else:
        row.update({{'active_candidates': active,
                    'whitelist': sorted(entry['whitelist']),
                    'blacklist': sorted(entry['blacklist'])}})
        unresolved.append(row)
print(json.dumps({{'assigned_atom_types': assigned,
                  'unresolved_or_ambiguous_atoms': unresolved}}))
"""
        diagnostic = subprocess.run(
            [python_executable, "-c", diagnostic_code],
            text=True,
            capture_output=True,
            cwd=out_dir,
            timeout=timeout_s,
        )
        diagnostic_payload: dict[str, Any] = {}
        if diagnostic.returncode == 0:
            try:
                parsed = _parse_last_json_line(diagnostic.stdout)
                if isinstance(parsed, dict):
                    diagnostic_payload = parsed
            except Exception as exc:
                audit["diagnostic_parse_error"] = repr(exc)
        partial_rows = diagnostic_payload.get("assigned_atom_types", [])
        unresolved_rows = diagnostic_payload.get(
            "unresolved_or_ambiguous_atoms", []
        )
        if partial_rows:
            audit["assigned_atom_types"] = partial_rows
            audit["partial_assignment_count"] = len(partial_rows)
            audit["unresolved_or_ambiguous_count"] = len(unresolved_rows)
            audit["blocker"] = {
                "reason": (
                    "Foyer typing was incomplete; unique SMARTS matches were "
                    "retained for projection, but unresolved atoms require an "
                    "audited force-field layer or reference-state fallback."
                )
            }
            with (out_dir / atom_types_csv).open(
                "w", newline="", encoding="utf-8"
            ) as handle:
                fieldnames = [
                    "idx", "name", "type", "atomic_number",
                    "typing_status", "production_ready",
                ]
                writer = csv.DictWriter(handle, fieldnames=fieldnames)
                writer.writeheader()
                for row in partial_rows:
                    writer.writerow(
                        {
                            "idx": row.get("idx"),
                            "name": row.get("name"),
                            "type": row.get("type", ""),
                            "atomic_number": row.get("atomic_number"),
                            "typing_status": "foyer_unique_partial_assignment",
                            "production_ready": False,
                        }
                    )
            audit["atom_types_csv"] = str(out_dir / atom_types_csv)
        audit["typing_diagnostic"] = {
            "returncode": diagnostic.returncode,
            "assigned_atom_count": len(partial_rows),
            "unresolved_or_ambiguous_atoms": unresolved_rows,
            "stderr": diagnostic.stderr[-4000:],
        }
    write_json(out_dir / f"{audit_name}.json", audit)
    return audit


def prepare_pe_aromatic_foyer_xml(base_xml: Path, out_dir: Path) -> tuple[Path, dict[str, Any]]:
    """Create an audited OPLS-AA XML copy with a typed benzylic CH environment.

    The bundled Foyer OPLS-AA XML contains nonbonded parameters for ``opls_515``
    but no SMARTS definition and assigns it a unique class.  The 10Q5 force
    field identifies this type as the all-atom CH in isopropylbenzene.  The PE
    aromatic branch carbon has exactly that local environment: one H, two
    aliphatic carbon neighbours, and one aromatic carbon neighbour.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    output = out_dir / "oplsaa_pe_aromatic_foyer.xml"
    source = base_xml.read_text(encoding="utf-8")
    pattern = re.compile(r'<Type name="opls_515"[^>]*/>')
    replacement = (
        '<Type name="opls_515" class="CT" element="C" mass="12.01100" '
        'def="[C;X4]([C])([C])([C;%opls_145])H" overrides="opls_137" '
        'desc="all-atom benzylic CH with two aliphatic C neighbours; audited PE aromatic overlay"/>'
    )
    updated, count = pattern.subn(replacement, source, count=1)
    if count != 1:
        raise ValueError(f"Expected one opls_515 AtomTypes entry in {base_xml}, replaced {count}")
    output.write_text(updated, encoding="utf-8")
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_foyer_overlay",
        "base_xml": str(base_xml),
        "output_xml": str(output),
        "base_sha256": hashlib.sha256(source.encode("utf-8")).hexdigest(),
        "output_sha256": hashlib.sha256(updated.encode("utf-8")).hexdigest(),
        "modified_atom_type": "opls_515",
        "assigned_class": "CT",
        "smarts_definition": "[C;X4]([C])([C])([C;%opls_145])H",
        "overrides": ["opls_137"],
        "chemical_basis": (
            "10Q5 atomtypes.atp describes opls_515 as all-atom C: CH, isopropyl benzene; "
            "the target branch carbon is bonded to H, two aliphatic carbons, and one aromatic carbon."
        ),
        "source_evidence": [
            "20260702/dry_membrane_candidate_source/10Q5.ff/atomtypes.atp",
            "20260702/dry_membrane_candidate_source/10Q5.ff/ffnonbonded.itp",
            str(base_xml),
        ],
        "base_forcefield_untouched": True,
        "accepted": True,
    }
    write_json(out_dir / "foyer_forcefield_overlay_audit.json", audit)
    return output, audit


def write_resp_model_plan(
    out_dir: Path,
    *,
    normal_repeat_residue_charge: int,
    crosslinker_charge: int,
    starting_cap: str,
    ending_cap: str,
    resp_cap: str,
) -> dict[str, Any]:
    models = [
        {
            "model_id": "starting_residue_resp",
            "formula_view": "starting_cap-normal-resp_cap",
            "model_components": [starting_cap, "normal_repeat_residue", resp_cap],
            "charge_constrained_part": "starting_cap-normal",
            "target_net_charge": normal_repeat_residue_charge,
            "residue_state": "PE_HEAD",
        },
        {
            "model_id": "normal_residue_resp",
            "formula_view": "resp_cap-normal-resp_cap",
            "model_components": [resp_cap, "normal_repeat_residue", resp_cap],
            "charge_constrained_part": "normal",
            "target_net_charge": normal_repeat_residue_charge,
            "residue_state": "PE_REPEAT",
        },
        {
            "model_id": "ending_residue_resp",
            "formula_view": "resp_cap-normal-ending_cap",
            "model_components": [resp_cap, "normal_repeat_residue", ending_cap],
            "charge_constrained_part": "normal-ending_cap",
            "target_net_charge": normal_repeat_residue_charge,
            "residue_state": "PE_TAIL",
        },
        {
            "model_id": "crosslinked_residue_resp",
            "formula_view": "resp_cap-branching-resp_cap / crosslinker / resp_cap-branching-resp_cap",
            "model_components": [
                "resp_cap-branching-resp_cap",
                "crosslinker",
                "resp_cap-branching-resp_cap",
            ],
            "charge_constrained_part": "complete model excluding four resp_cap groups",
            "target_net_charge": crosslinker_charge,
            "residue_state": "PE_XAR",
        },
    ]
    qm_files = write_resp_qm_inputs(out_dir, models)
    qm_by_id = {row["model_id"]: row for row in qm_files}
    equivalent_atoms = {
        "created_at": utc_timestamp(),
        "policy": (
            "RDKit graph-symmetry classes after atom-map labels are removed; "
            "groups are explicit, auditable, and user-overridable before fitting"
        ),
        "models": [
            {
                "model_id": model["model_id"],
                "groups": qm_by_id[model["model_id"]]["equivalent_atom_groups"],
            }
            for model in models
        ],
    }
    constraints = {
        "created_at": utc_timestamp(),
        "normal_repeat_residue_charge": normal_repeat_residue_charge,
        "crosslinker_charge": crosslinker_charge,
        "models": [
            {
                "model_id": model["model_id"],
                "charge_constrained_part": model["charge_constrained_part"],
                "target_net_charge": model["target_net_charge"],
                "constrained_atom_ids": qm_by_id[model["model_id"]]["charge_constrained_atoms"],
                "model_total_charge": model["target_net_charge"],
            }
            for model in models
        ],
    }
    plan = {
        "created_at": utc_timestamp(),
        "phase": "resp_model_planning",
        "reference_method": {
            "source_file": "../../1R.gjf",
            "gaussian_route": "#p opt freq b3lyp/6-311g(d,p) scrf=(smd,solvent=water)",
            "orca_template_translation": "! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF",
            "review_required": True,
        },
        "orca": {"preferred": True, "input_templates_written": True},
        "multiwfn": {"preferred": True, "input_templates_written": False},
        "models": models,
        "qm_input_files": qm_files,
        "accepted": True,
        "production_ready": False,
        "next_required_stage": "run ORCA optimization/ESP, then run constrained RESP fitting",
    }
    write_json(out_dir / "resp_model_plan.json", plan)
    write_json(out_dir / "resp_equivalent_atoms.json", equivalent_atoms)
    write_json(out_dir / "resp_charge_constraints.json", constraints)
    write_json(
        out_dir / "resp_fit_audit.json",
        {
            "created_at": utc_timestamp(),
            "attempted": False,
            "success": False,
            "reason": "This stage generated auditable RESP model structures, ORCA templates, and constraints; QM/RESP execution is a later stage in the same goal.",
            "qm_input_files": qm_files,
        },
    )
    with (out_dir / "residue_charge_table.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["residue_state", "source_model", "target_net_charge", "resp_charge_status"])
        writer.writeheader()
        for model in models:
            writer.writerow(
                {
                    "residue_state": model["residue_state"],
                    "source_model": model["model_id"],
                    "target_net_charge": model["target_net_charge"],
                    "resp_charge_status": "planned_not_fit",
                }
            )
    return plan


def write_placeholder_forcefield_plans(out_dir: Path) -> None:
    write_json(
        out_dir / "rtp_generation_audit.json",
        {
            "created_at": utc_timestamp(),
            "attempted": False,
            "success": False,
            "reason": "RTP generation requires completed RESP charges. Foyer atom types and RESP plan are available as upstream inputs.",
        },
    )
    write_json(
        out_dir / "specbond_generation_audit.json",
        {
            "created_at": utc_timestamp(),
            "attempted": False,
            "success": False,
            "planned_rules": [
                {
                    "description": "connect aromatic crosslinker ports to two PE_BRANCH residues after fragment replacement",
                    "status": "planned_not_written",
                }
            ],
        },
    )
    with (out_dir / "parameter_completeness_report.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["category", "missing_count", "status", "reason"])
        writer.writeheader()
        writer.writerow(
            {
                "category": "all",
                "missing_count": "",
                "status": "not_checked",
                "reason": "Requires generated production RTP/topology after RESP charge fitting.",
            }
        )


def write_atom_type_override_candidates(out_dir: Path) -> dict[str, Any]:
    candidates = [
        {
            "environment": "ordinary PE terminal CH3",
            "model_atoms": "PE_HEAD C1 / PE_TAIL C2",
            "primary_candidate": "opls_135",
            "basis": "Foyer assigned alkane CH3 in ordinary PE HEAD-REPEAT-TAIL model",
            "review_status": "foyer_confirmed_for_ordinary_model",
        },
        {
            "environment": "ordinary PE internal CH2",
            "model_atoms": "PE_HEAD C2 / PE_REPEAT C1,C2 / PE_TAIL C1",
            "primary_candidate": "opls_136",
            "basis": "Foyer assigned alkane CH2 in ordinary PE HEAD-REPEAT-TAIL model",
            "review_status": "foyer_confirmed_for_ordinary_model",
        },
        {
            "environment": "aliphatic H on saturated PE carbon",
            "model_atoms": "all PE aliphatic hydrogens",
            "primary_candidate": "opls_140",
            "basis": "Foyer assigned alkane H in ordinary PE HEAD-REPEAT-TAIL model",
            "review_status": "foyer_confirmed_for_ordinary_model",
        },
        {
            "environment": "branching benzylic CH bonded to two aliphatic carbons, one aromatic carbon, and H",
            "model_atoms": "A_BR_C1 / B_BR_C1",
            "primary_candidate": "opls_515",
            "secondary_candidate": "opls_137",
            "basis": (
                "10Q5 atomtypes.atp labels opls_515 as all-atom C: CH, isopropyl benzene; "
                "standard Foyer OPLS-AA has opls_515 nonbonded parameters but no SMARTS definition, "
                "which explains the crosslinked Foyer failure."
            ),
            "review_status": "review_required_before_rtp_generation",
        },
        {
            "environment": "branching tail-side aliphatic CH2 bonded to two aliphatic carbons",
            "model_atoms": "A_BR_C2 / B_BR_C2",
            "primary_candidate": "opls_136",
            "basis": "alkane-like CH2 environment unless RESP/force-field review selects a substituted-benzyl specific type",
            "review_status": "review_required_before_rtp_generation",
        },
        {
            "environment": "para-phenylene aromatic carbon",
            "model_atoms": "XL_C1..XL_C6",
            "primary_candidate": "opls_145",
            "basis": "10Q5 and Foyer OPLS-AA benzene aromatic carbon type",
            "review_status": "review_required_for_substituted_ring_ipso_atoms",
        },
        {
            "environment": "aromatic hydrogen on para-phenylene",
            "model_atoms": "XL_C2_H1 / XL_C3_H1 / XL_C5_H1 / XL_C6_H1",
            "primary_candidate": "opls_146",
            "basis": "10Q5 and Foyer OPLS-AA benzene aromatic hydrogen type",
            "review_status": "review_required_for_substituted_ring",
        },
    ]
    csv_path = out_dir / "atom_type_override_candidates.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "environment",
            "model_atoms",
            "primary_candidate",
            "secondary_candidate",
            "basis",
            "review_status",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in candidates:
            writer.writerow({key: row.get(key, "") for key in fieldnames})
    audit = {
        "created_at": utc_timestamp(),
        "phase": "atom_type_override_candidate_planning",
        "purpose": "review scaffold for environments not fully covered by standard Foyer OPLS-AA",
        "source_evidence": [
            "20260702/dry_membrane_candidate_source/10Q5.ff/atomtypes.atp",
            "20260702/dry_membrane_candidate_source/10Q5.ff/ffnonbonded.itp",
            "foyer/forcefields/xml/oplsaa.xml from the installed Foyer package",
            "ps_dvb_crosslink_20260713/inputs/10Q5_ps_dvb_overlay/10Q5.ff/ps_dvb_mechanical_smoke.rtp",
        ],
        "candidates_csv": str(csv_path),
        "candidates": candidates,
        "production_ready": False,
        "accepted": True,
    }
    write_json(out_dir / "atom_type_override_candidates.json", audit)
    return audit


def write_generic_atom_types_placeholder(out_dir: Path, csv_name: str, *, status: str, model: str) -> None:
    with (out_dir / csv_name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["model", "atom_name", "atom_type", "typing_status", "production_ready"])
        writer.writeheader()
        writer.writerow(
            {
                "model": model,
                "atom_name": "",
                "atom_type": "",
                "typing_status": status,
                "production_ready": False,
            }
        )


def write_xyz_model(path: Path, atoms: list[ModelAtom], coordinates: dict[str, tuple[float, float, float]], *, title: str) -> None:
    lines = [str(len(atoms)), title]
    for atom in atoms:
        x, y, z = coordinates[atom.atom_id]
        lines.append(f"{atom.element:<2} {x:>12.6f} {y:>12.6f} {z:>12.6f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_orca_template(
    path: Path,
    xyz_path: Path,
    *,
    charge: int,
    multiplicity: int = 1,
    nprocs: int = 8,
    maxcore_mb: int = 1200,
) -> None:
    lines = [
        "# Generated by crosspargen from goal_20260723_0 RESP model planning.",
        "# Method translated from reference Gaussian route in ../../1R.gjf:",
        "# #p opt freq b3lyp/6-311g(d,p) scrf=(smd,solvent=water)",
        "! B3LYP 6-311G(d,p) Opt Freq RESP SMD(water) TightSCF",
        f"%pal nprocs {nprocs} end",
        f"%maxcore {maxcore_mb}",
        "%chelpg",
        "  RESPPENALTY HYPERBOLIC",
        "  RESPWA 0.0005",
        "  RESPWB 0.1",
        "end",
        "%geom",
        "  MaxIter 200",
        "end",
        "",
        f"* xyzfile {charge} {multiplicity} {xyz_path.name}",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _new_resp_atom(
    atoms: list[ModelAtom],
    coords: dict[str, tuple[float, float, float]],
    atom_id: str,
    element: str,
    x: float,
    y: float,
    z: float,
    *,
    residue_state: str,
    role: str,
) -> None:
    _add_model_atom(
        atoms,
        coords,
        atom_id=atom_id,
        element=element,
        residue_state=residue_state,
        residue_index=1,
        atom_role=role,
        rtp_atom_name=atom_id,
        source="RESP capped model",
        xyz=(x, y, z),
    )


def _build_resp_model_from_mapped_smiles(
    *,
    model_id: str,
    mapped_smiles: str,
    residue_state: str,
    atom_names: dict[int, str],
    cap_maps: set[int],
    crosslinker_maps: set[int] | None = None,
) -> tuple[
    list[ModelAtom],
    list[ModelBond],
    dict[str, tuple[float, float, float]],
    dict[str, int],
]:
    """Embed a mapped all-atom RESP model and preserve atom provenance.

    Atom-map numbers define residue/cap membership, while canonical symmetry
    ranks are computed after removing map labels.  This gives reproducible
    equivalent-atom suggestions without confusing provenance labels with
    chemistry.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except Exception as exc:  # pragma: no cover - environment blocker is audited by caller
        raise RuntimeError("RDKit is required to generate RESP model geometries") from exc

    heavy = Chem.MolFromSmiles(mapped_smiles)
    if heavy is None:
        raise ValueError(f"Could not parse RESP mapped SMILES for {model_id}: {mapped_smiles}")
    mol = Chem.AddHs(heavy)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20260723
    params.useRandomCoords = True
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError(f"RDKit ETKDG embedding failed for {model_id}")
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=1000)

    rank_mol = Chem.Mol(mol)
    for atom in rank_mol.GetAtoms():
        atom.SetAtomMapNum(0)
    ranks = list(Chem.CanonicalRankAtoms(rank_mol, breakTies=False, includeChirality=True))
    crosslinker_maps = crosslinker_maps or set()
    conf = mol.GetConformer()
    atoms: list[ModelAtom] = []
    bonds: list[ModelBond] = []
    coords: dict[str, tuple[float, float, float]] = {}
    equivalence: dict[str, int] = {}
    atom_ids: dict[int, str] = {}
    hydrogen_counts: dict[str, int] = {}

    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        map_num = atom.GetAtomMapNum()
        if atom.GetAtomicNum() != 1:
            if map_num not in atom_names:
                raise ValueError(f"No atom name for map {map_num} in {model_id}")
            atom_id = atom_names[map_num]
            parent_map = map_num
        else:
            neighbours = list(atom.GetNeighbors())
            if len(neighbours) != 1:
                raise ValueError(f"Hydrogen {idx} in {model_id} has {len(neighbours)} neighbours")
            parent = neighbours[0]
            parent_map = parent.GetAtomMapNum()
            parent_name = atom_names[parent_map]
            hydrogen_counts[parent_name] = hydrogen_counts.get(parent_name, 0) + 1
            atom_id = f"{parent_name}H{hydrogen_counts[parent_name]}"
        role = "resp_cap" if parent_map in cap_maps else (
            "crosslinker_core" if parent_map in crosslinker_maps else "residue_core"
        )
        point = conf.GetAtomPosition(idx)
        _new_resp_atom(
            atoms,
            coords,
            atom_id,
            atom.GetSymbol(),
            point.x,
            point.y,
            point.z,
            residue_state=residue_state,
            role=role,
        )
        atom_ids[idx] = atom_id
        equivalence[atom_id] = int(ranks[idx])

    for bond in mol.GetBonds():
        order = "ar" if bond.GetIsAromatic() else str(int(round(bond.GetBondTypeAsDouble())))
        bonds.append(
            ModelBond(
                atom_ids[bond.GetBeginAtomIdx()],
                atom_ids[bond.GetEndAtomIdx()],
                order,
                f"RDKit mapped RESP model {model_id}",
            )
        )
    return atoms, bonds, coords, equivalence


def build_resp_model(model_id: str) -> tuple[
    list[ModelAtom],
    list[ModelBond],
    dict[str, tuple[float, float, float]],
    dict[str, int],
]:
    if model_id == "starting_residue_resp":
        return _build_resp_model_from_mapped_smiles(
            model_id=model_id,
            mapped_smiles="[CH3:1][CH2:2][CH3:101]",
            residue_state="PE_HEAD",
            atom_names={1: "C1", 2: "C2", 101: "RC"},
            cap_maps={101},
        )
    if model_id == "normal_residue_resp":
        return _build_resp_model_from_mapped_smiles(
            model_id=model_id,
            mapped_smiles="[CH3:101][CH2:1][CH2:2][CH3:102]",
            residue_state="PE_REPEAT",
            atom_names={101: "LC", 1: "C1", 2: "C2", 102: "RC"},
            cap_maps={101, 102},
        )
    if model_id == "ending_residue_resp":
        return _build_resp_model_from_mapped_smiles(
            model_id=model_id,
            mapped_smiles="[CH3:101][CH2:1][CH3:2]",
            residue_state="PE_TAIL",
            atom_names={101: "LC", 1: "C1", 2: "C2"},
            cap_maps={101},
        )
    if model_id == "crosslinked_residue_resp":
        mapped = (
            "[CH3:101][CH:1]([c:11]1[cH:12][cH:13][c:14]"
            "([CH:3]([CH3:103])[CH2:4][CH3:104])[cH:15][cH:16]1)"
            "[CH2:2][CH3:102]"
        )
        names = {
            1: "A1", 2: "A2", 3: "B1", 4: "B2",
            11: "X1", 12: "X2", 13: "X3", 14: "X4", 15: "X5", 16: "X6",
            101: "Q1", 102: "Q2", 103: "Q3", 104: "Q4",
        }
        return _build_resp_model_from_mapped_smiles(
            model_id=model_id,
            mapped_smiles=mapped,
            residue_state="PE_XAR",
            atom_names=names,
            cap_maps={101, 102, 103, 104},
            crosslinker_maps={11, 12, 13, 14, 15, 16},
        )
    raise ValueError(f"Unknown RESP model id: {model_id}")


def write_resp_qm_inputs(out_dir: Path, models: list[dict[str, Any]]) -> list[dict[str, Any]]:
    model_dir = out_dir / "resp_models"
    model_dir.mkdir(parents=True, exist_ok=True)
    files: list[dict[str, Any]] = []
    for model in models:
        model_id = model["model_id"]
        atoms, bonds, coords, equivalence = build_resp_model(model_id)
        xyz = model_dir / f"{model_id}.xyz"
        inp = model_dir / f"{model_id}.inp"
        graph = model_dir / f"{model_id}_graph.json"
        write_xyz_model(xyz, atoms, coords, title=f"{model_id} generated from {model['formula_view']}")
        write_orca_template(inp, xyz, charge=int(model["target_net_charge"]))
        groups_by_rank: dict[int, list[str]] = {}
        for atom in atoms:
            groups_by_rank.setdefault(equivalence[atom.atom_id], []).append(atom.atom_id)
        equivalent_groups = [members for members in groups_by_rank.values() if len(members) > 1]
        constrained_atoms = [atom.atom_id for atom in atoms if atom.atom_role != "resp_cap"]
        write_json(
            graph,
            {
                "model_id": model_id,
                "formula_view": model["formula_view"],
                "target_net_charge": model["target_net_charge"],
                "nodes": [
                    {
                        **asdict(atom),
                        "xyz": coords[atom.atom_id],
                        "equivalence_class": equivalence[atom.atom_id],
                        "in_charge_constrained_part": atom.atom_id in constrained_atoms,
                    }
                    for atom in atoms
                ],
                "edges": [asdict(bond) for bond in bonds],
                "equivalent_atom_groups": equivalent_groups,
                "charge_constrained_atoms": constrained_atoms,
            },
        )
        files.append(
            {
                "model_id": model_id,
                "xyz": str(xyz),
                "orca_input": str(inp),
                "graph_json": str(graph),
                "atom_count": len(atoms),
                "bond_count": len(bonds),
                "equivalent_atom_groups": equivalent_groups,
                "charge_constrained_atoms": constrained_atoms,
            }
        )
    return files


def write_not_requested_foyer_audit(out_dir: Path, *, audit_name: str, mol2: str, atom_types_csv: str, model: str) -> None:
    write_json(
        out_dir / f"{audit_name}.json",
        {
            "created_at": utc_timestamp(),
            "phase": audit_name,
            "attempted": False,
            "success": False,
            "input_topology": mol2,
            "atom_types_csv": str(out_dir / atom_types_csv),
            "blocker": "Foyer atom typing was not requested for this planning run.",
        },
    )
    write_generic_atom_types_placeholder(out_dir, atom_types_csv, status="foyer_not_requested", model=model)


def _pe_aromatic_blockers(checks: dict[str, bool], *, crosslinker_info: dict[str, Any], foyer_audits: dict[str, Any] | None) -> list[str]:
    blockers: list[str] = []
    if not checks["chemical_inputs_valid"]:
        blockers.append("Chemical input validation failed; inspect normalized_port_map.json.")
    if not checks["ordinary_atom_typing_model_written"]:
        blockers.append("Ordinary atom-typing model was not written.")
    if not checks["crosslinked_atom_typing_model_written"]:
        blockers.append("Crosslinked atom-typing model was not written.")
    if not checks["resp_models_planned"]:
        blockers.append("RESP model planning failed.")
    if not checks.get("atom_type_candidates_written", True):
        blockers.append("Atom-type override candidate audit was not written.")
    if not checks["foyer_typing_ok_or_not_requested"]:
        if foyer_audits:
            if not foyer_audits["ordinary"]["success"]:
                blockers.append("Ordinary Foyer atom typing failed; inspect foyer_typing_audit.json.")
            if not foyer_audits["crosslinked"]["success"]:
                reason = (foyer_audits["crosslinked"].get("blocker") or {}).get("reason", "unknown")
                blockers.append(f"Crosslinked Foyer atom typing failed ({reason}); inspect crosslinked_foyer_typing_audit.json.")
        else:
            blockers.append("Foyer atom typing was requested but no Foyer audit was produced.")
    return blockers


def write_pe_aromatic_crosslink_input_package(
    out_dir: Path,
    *,
    polymer_name: str,
    normal_repeat_residue: str,
    branching_residue: str,
    crosslinker: str,
    normal_repeat_residue_charge: int,
    crosslinker_charge: int,
    starting_cap: str = "H",
    ending_cap: str = "H",
    resp_cap: str = "CH3",
    run_foyer: bool = False,
    foyer_python: str = sys.executable,
    foyer_xml: str | None = None,
    use_suggested_crosslinker: bool = False,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    cru_info = normalize_two_port_cru(normal_repeat_residue, polymer_name=polymer_name)
    residue_plan = residue_state_plan_from_cru(
        cru_info,
        head_cap=starting_cap,
        tail_cap=ending_cap,
        resp_head_cap=resp_cap,
        resp_tail_cap=resp_cap,
    )
    branching_info = normalize_three_port_branching_residue(branching_residue)
    crosslinker_info = normalize_two_port_aromatic_crosslinker(
        crosslinker,
        use_suggested_if_invalid=use_suggested_crosslinker,
    )
    normalized_port_map = {
        "created_at": utc_timestamp(),
        "normal_repeat_residue": cru_info,
        "branching_residue": branching_info,
        "crosslinker": crosslinker_info,
        "accepted": cru_info["normalized_cru"] == PE_MAPPED_CRU and branching_info["accepted"] and crosslinker_info["accepted"],
    }
    chemical_audit = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_chemical_input_expansion",
        "polymer": polymer_name,
        "inputs": {
            "normal_repeat_residue": normal_repeat_residue,
            "branching_residue": branching_residue,
            "crosslinker": crosslinker,
            "normal_repeat_residue_charge": normal_repeat_residue_charge,
            "crosslinker_charge": crosslinker_charge,
            "starting_cap": starting_cap,
            "ending_cap": ending_cap,
            "resp_cap": resp_cap,
        },
        "effective_inputs": {
            "normal_repeat_residue": cru_info["normalized_cru"],
            "branching_residue": branching_info["normalized_branching_residue"],
            "crosslinker": crosslinker_info["effective_crosslinker"],
        },
        "accepted": normalized_port_map["accepted"],
    }
    write_json(out_dir / "chemical_input_audit.json", chemical_audit)
    write_json(out_dir / "normalized_port_map.json", normalized_port_map)
    write_json(out_dir / "residue_state_plan.json", residue_plan)
    model_audits = write_pe_aromatic_model_outputs(out_dir, polymer_name=polymer_name)
    resp_plan = write_resp_model_plan(
        out_dir,
        normal_repeat_residue_charge=normal_repeat_residue_charge,
        crosslinker_charge=crosslinker_charge,
        starting_cap=starting_cap,
        ending_cap=ending_cap,
        resp_cap=resp_cap,
    )
    foyer_audits: dict[str, Any] | None = None
    foyer_overlay_audit: dict[str, Any] | None = None
    if run_foyer and normalized_port_map["accepted"]:
        base_foyer_xml = Path(foyer_xml).resolve() if foyer_xml else find_foyer_forcefield_xml(
            out_dir, python_executable=foyer_python
        )
        effective_foyer_xml = foyer_xml
        if base_foyer_xml is not None and base_foyer_xml.exists():
            overlay_xml, foyer_overlay_audit = prepare_pe_aromatic_foyer_xml(base_foyer_xml, out_dir)
            effective_foyer_xml = str(overlay_xml)
        ordinary = attempt_foyer_atom_typing_for_mol2(
            out_dir / "oligomer_for_atom_typing.mol2",
            out_dir,
            audit_name="foyer_typing_audit",
            atom_types_csv="residue_atom_types.csv",
            python_executable=foyer_python,
            forcefield_xml=effective_foyer_xml,
        )
        crosslinked = attempt_foyer_atom_typing_for_mol2(
            out_dir / "crosslinked_atom_typing_model.mol2",
            out_dir,
            audit_name="crosslinked_foyer_typing_audit",
            atom_types_csv="crosslinked_residue_atom_types.csv",
            python_executable=foyer_python,
            forcefield_xml=effective_foyer_xml,
        )
        foyer_audits = {"ordinary": ordinary, "crosslinked": crosslinked}
    elif run_foyer:
        write_json(
            out_dir / "foyer_typing_audit.json",
            {
                "created_at": utc_timestamp(),
                "attempted": False,
                "success": False,
                "blocker": "Chemical input validation failed; fix crosslinker input or rerun with --use-suggested-crosslinker.",
            },
        )
    else:
        write_not_requested_foyer_audit(
            out_dir,
            audit_name="foyer_typing_audit",
            mol2=str(out_dir / "oligomer_for_atom_typing.mol2"),
            atom_types_csv="residue_atom_types.csv",
            model="ordinary_pe_head_repeat_tail",
        )
        write_not_requested_foyer_audit(
            out_dir,
            audit_name="crosslinked_foyer_typing_audit",
            mol2=str(out_dir / "crosslinked_atom_typing_model.mol2"),
            atom_types_csv="crosslinked_residue_atom_types.csv",
            model="pe_aromatic_crosslinked_local_context",
        )
    write_placeholder_forcefield_plans(out_dir)
    atom_type_candidates = write_atom_type_override_candidates(out_dir)
    build_plan = {
        "created_at": utc_timestamp(),
        "target": {
            "polymer": polymer_name,
            "chain_count": 10,
            "degree_of_polymerization": 150,
            "crosslinker_count": 120,
            "effective_crosslinker": crosslinker_info["effective_crosslinker"],
        },
        "selector_policy": [
            "different chains preferred",
            "non-terminal repeat positions",
            "balanced per-chain crosslink counts",
            "balanced spatial distribution",
            "reasonable local geometry before replacement",
        ],
        "status": "planned_not_built",
    }
    write_json(out_dir / "crosslink_selection_report.json", build_plan)
    with (out_dir / "crosslink_selection_report.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["field", "value"])
        writer.writeheader()
        for key, value in build_plan["target"].items():
            writer.writerow({"field": key, "value": value})
    for name in ["crosslink_insertion_map.csv", "pdb2gmx_special_bond_check.csv", "cleanup_loop_summary.csv"]:
        with (out_dir / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["status", "reason"])
            writer.writeheader()
            writer.writerow({"status": "not_run", "reason": "Downstream structure/topology/cleanup stage not executed yet."})
    write_json(
        out_dir / "final_qc.json",
        {
            "created_at": utc_timestamp(),
            "attempted": False,
            "accepted": False,
            "reason": "Final structure cleanup/QC requires downstream build stages.",
        },
    )
    run_manifest = {
        "created_at": utc_timestamp(),
        "goal": "goal_20260723_0",
        "out_dir": str(out_dir),
        "non_overwrite_policy": "old dated workflows are reference-only; outputs written inside crosspargen_20260718",
        "artifacts": sorted(path.name for path in out_dir.iterdir() if path.is_file()),
    }
    write_json(out_dir / "run_manifest.json", run_manifest)
    checks = {
        "chemical_inputs_valid": normalized_port_map["accepted"],
        "ordinary_atom_typing_model_written": model_audits["ordinary"]["accepted"],
        "crosslinked_atom_typing_model_written": model_audits["crosslinked"]["accepted"],
        "resp_models_planned": resp_plan["accepted"],
        "atom_type_candidates_written": atom_type_candidates["accepted"],
        "foyer_typing_ok_or_not_requested": True
        if not run_foyer
        else bool(foyer_audits and foyer_audits["ordinary"]["success"] and foyer_audits["crosslinked"]["success"]),
    }
    summary = {
        "created_at": utc_timestamp(),
        "phase": "pe_aromatic_crosslink_input_package",
        "out_dir": str(out_dir),
        "passed": all(checks.values()),
        "checks": checks,
        "foyer_overlay": foyer_overlay_audit,
        "blockers": _pe_aromatic_blockers(checks, crosslinker_info=crosslinker_info, foyer_audits=foyer_audits),
        "warnings": [
            "Original crosslinker input was invalid and the audited suggested para-phenylene form was used explicitly."
        ]
        if (not crosslinker_info["input_validation"]["valid_para_phenylene_two_port"] and crosslinker_info["accepted"])
        else [],
        "next_required_stages": [
            "run ORCA/Multiwfn RESP fitting",
            "write production RTP/specbond files",
            "build 10x150 PE structure with 120 aromatic crosslinks",
            "run latest cleanup loop and final QC",
        ],
    }
    write_json(out_dir / "pe_aromatic_input_package_summary.json", summary)
    return summary


def write_pe_chemical_input_package(
    out_dir: Path,
    *,
    polymer_name: str,
    cru: str,
    crosslink_fragment: str | None = None,
    head_cap: str = "H",
    tail_cap: str = "H",
    resp_head_cap: str = "CH3",
    resp_tail_cap: str = "CH3",
    run_foyer: bool = False,
    foyer_python: str = sys.executable,
    foyer_xml: str | None = None,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    cru_info = normalize_two_port_cru(cru, polymer_name=polymer_name)
    residue_plan = residue_state_plan_from_cru(
        cru_info,
        head_cap=head_cap,
        tail_cap=tail_cap,
        resp_head_cap=resp_head_cap,
        resp_tail_cap=resp_tail_cap,
    )
    chemical_audit = {
        "created_at": utc_timestamp(),
        "phase": "chemical_input_expansion",
        "source_reference": "pe_foyer_crosslink_20260717",
        "polymer": {
            "name": polymer_name,
            "input_cru": cru,
            "normalized_cru": cru_info["normalized_cru"],
            "port_assignment_policy": cru_info["port_assignment_policy"],
            "port_semantics": cru_info["port_semantics"],
            "core_atoms": cru_info["core_atoms"],
            "internal_mapped_smarts": cru_info["internal_mapped_smarts"],
            "real_chain_caps": {"head": head_cap, "tail": tail_cap},
            "resp_caps": {"head_side": resp_head_cap, "tail_side": resp_tail_cap},
            "residue_states": [row["state"] for row in residue_plan["residue_states"]],
            "warnings": cru_info["warnings"],
        },
        "accepted": True,
    }
    write_json(out_dir / "chemical_input_audit.json", chemical_audit)
    write_json(out_dir / "residue_state_plan.json", residue_plan)
    oligomer = write_oligomer_outputs(out_dir, polymer_name=polymer_name)
    fragment_audit = None
    if crosslink_fragment:
        fragment_audit = parse_four_port_crosslink_fragment(crosslink_fragment)
        write_json(out_dir / "crosslink_fragment_input_audit.json", fragment_audit)
    foyer_audit = None
    if run_foyer:
        foyer_audit = attempt_foyer_atom_typing(out_dir, python_executable=foyer_python, forcefield_xml=foyer_xml)
    summary = {
        "created_at": utc_timestamp(),
        "phase": "pe_chemical_input_package",
        "out_dir": str(out_dir),
        "chemical_input": str(out_dir / "chemical_input_audit.json"),
        "residue_state_plan": str(out_dir / "residue_state_plan.json"),
        "oligomer_validation": str(out_dir / "oligomer_validation.json"),
        "crosslink_fragment_input": str(out_dir / "crosslink_fragment_input_audit.json") if fragment_audit else None,
        "foyer_typing": str(out_dir / "foyer_typing_audit.json") if foyer_audit else None,
        "foyer": None
        if foyer_audit is None
        else {
            "requested": True,
            "success": foyer_audit["success"],
            "foyer_version": foyer_audit.get("foyer_version"),
            "forcefield_xml": foyer_audit.get("forcefield_xml"),
            "residue_atom_types_csv": str(out_dir / "residue_atom_types.csv"),
        },
        "checks": {
            "cru_normalized": chemical_audit["polymer"]["normalized_cru"] == PE_MAPPED_CRU,
            "three_residue_states": len(residue_plan["residue_states"]) == 3,
            "oligomer_has_atom_typing_context": oligomer["central_residue_has_real_carbon_neighbors"],
            "crosslink_fragment_ports_ok": True if fragment_audit is None else fragment_audit["accepted"],
            "foyer_typing_ok_or_not_requested": True if foyer_audit is None else foyer_audit["success"],
        },
    }
    summary["passed"] = all(summary["checks"].values())
    write_json(out_dir / "chemical_input_package_summary.json", summary)
    return summary
