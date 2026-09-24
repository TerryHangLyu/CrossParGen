from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping
from typing import Any


ExternalAtomResolver = Callable[[dict[str, Any], dict[str, Any]], str | None]


def _bond_order(order: Any) -> float | str:
    if str(order).lower() == "ar":
        return "ar"
    return float(order)


def infer_planarity_impropers(
    graph: Mapping[str, Any],
    selected_source_atoms: Iterable[str],
    atom_name_by_source: Mapping[str, str],
    *,
    external_atom_resolver: ExternalAtomResolver | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """Infer aromatic and carbonyl impropers from a complete typed graph.

    Concrete assignments contain only atoms available to an RTP residue, including
    any explicit ``+atom``/``-atom`` references returned by the external resolver.
    A one-atom unresolved boundary is retained as an auditable special-bond
    template. Anything less well defined is reported as unresolved.
    """

    nodes = {node["mol2_name"]: node for node in graph["nodes"]}
    adjacency: dict[str, list[tuple[str, Any]]] = defaultdict(list)
    for edge in graph["edges"]:
        adjacency[edge["a"]].append((edge["b"], edge["order"]))
        adjacency[edge["b"]].append((edge["a"], edge["order"]))

    selected = set(selected_source_atoms)
    internal: list[dict[str, Any]] = []
    special_bond: list[dict[str, Any]] = []
    unresolved: list[dict[str, Any]] = []
    seen: set[tuple[tuple[str, ...], str]] = set()

    def emit(
        *,
        center_source: str,
        outer_sources: tuple[str, str, str],
        macro: str,
        chemical_class: str,
    ) -> None:
        source_tuple = (
            outer_sources[0],
            outer_sources[1],
            center_source,
            outer_sources[2],
        )
        names: list[str] = []
        external_sources: list[str] = []
        for source in source_tuple:
            if source in atom_name_by_source:
                names.append(atom_name_by_source[source])
                continue
            resolved = None
            if external_atom_resolver is not None:
                resolved = external_atom_resolver(nodes[center_source], nodes[source])
            if resolved:
                names.append(resolved)
            else:
                names.append("<SPECIAL_BOND_ATOM>")
                external_sources.append(source)

        record = {
            "atoms": tuple(names),
            "source_atoms": source_tuple,
            "macro": macro,
            "center": atom_name_by_source[center_source],
            "center_source_atom": center_source,
            "center_element": nodes[center_source]["element"],
            "chemical_class": chemical_class,
        }
        key = (tuple(names), macro)
        if key in seen:
            return
        seen.add(key)
        if not external_sources:
            internal.append(record)
            return
        record["external_source_atoms"] = tuple(external_sources)
        record["external_atoms"] = tuple(
            nodes[source]["local_atom_name"] for source in external_sources
        )
        record["external_residue_instances"] = tuple(
            nodes[source].get("residue_instance_id", "")
            for source in external_sources
        )
        if len(external_sources) == 1:
            record["status"] = "requires_topology_augmentation"
            special_bond.append(record)
        else:
            record["status"] = "unresolved_multiple_external_atoms"
            unresolved.append(record)

    for center_source in sorted(selected):
        node = nodes[center_source]
        neighbors = adjacency[center_source]
        aromatic_neighbors = [
            neighbor
            for neighbor, order in neighbors
            if _bond_order(order) == "ar"
        ]
        if (
            node.get("element") in {"C", "N"}
            and len(aromatic_neighbors) == 2
            and len(neighbors) == 3
        ):
            substituent = next(
                neighbor
                for neighbor, _order in neighbors
                if neighbor not in aromatic_neighbors
            )
            emit(
                center_source=center_source,
                outer_sources=(
                    aromatic_neighbors[0],
                    aromatic_neighbors[1],
                    substituent,
                ),
                macro="improper_Z_CA_X_Y",
                chemical_class=(
                    "aromatic_carbon_planarity"
                    if node["element"] == "C"
                    else "aromatic_nitrogen_planarity"
                ),
            )

        if node.get("element") != "C":
            continue
        double_oxygen = [
            neighbor
            for neighbor, order in neighbors
            if _bond_order(order) == 2.0 and nodes[neighbor]["element"] == "O"
        ]
        if not double_oxygen:
            continue
        other = [
            neighbor
            for neighbor, _order in neighbors
            if neighbor not in double_oxygen
        ]
        if len(double_oxygen) != 1 or len(other) != 2:
            unresolved.append(
                {
                    "center": atom_name_by_source[center_source],
                    "center_source_atom": center_source,
                    "chemical_class": "carbonyl_planarity",
                    "status": "unexpected_carbonyl_coordination",
                    "double_oxygen_count": len(double_oxygen),
                    "other_neighbor_count": len(other),
                }
            )
            continue
        single_neighbor_elements = {nodes[source]["element"] for source in other}
        chemical_class = (
            "amide_carbonyl_planarity"
            if "N" in single_neighbor_elements
            else "ester_carbonyl_planarity"
            if "O" in single_neighbor_elements
            else "carbonyl_planarity"
        )
        emit(
            center_source=center_source,
            outer_sources=(other[0], other[1], double_oxygen[0]),
            macro="improper_O_C_X_Y",
            chemical_class=chemical_class,
        )

    return {
        "internal": internal,
        "special_bond": special_bond,
        "unresolved": unresolved,
    }
