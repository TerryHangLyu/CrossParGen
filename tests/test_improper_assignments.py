from crosspargen.improper_assignments import infer_planarity_impropers


def aromatic_graph():
    return {
        "nodes": [
            {"mol2_name": "A", "local_atom_name": "CA", "element": "C"},
            {"mol2_name": "B", "local_atom_name": "CB", "element": "C"},
            {"mol2_name": "C", "local_atom_name": "CC", "element": "C"},
            {"mol2_name": "H", "local_atom_name": "HC", "element": "H"},
        ],
        "edges": [
            {"a": "A", "b": "C", "order": "ar"},
            {"a": "B", "b": "C", "order": "ar"},
            {"a": "C", "b": "H", "order": 1.0},
        ],
    }


def test_internal_aromatic_improper_is_concrete():
    graph = aromatic_graph()
    result = infer_planarity_impropers(
        graph,
        {"A", "B", "C", "H"},
        {name: name for name in ("A", "B", "C", "H")},
    )
    assert result["unresolved"] == []
    assert result["special_bond"] == []
    assert result["internal"][0]["atoms"] == ("A", "B", "C", "H")
    assert result["internal"][0]["macro"] == "improper_Z_CA_X_Y"


def test_sequential_boundary_can_be_written_with_plus_atom():
    graph = aromatic_graph()
    result = infer_planarity_impropers(
        graph,
        {"A", "B", "C"},
        {name: name for name in ("A", "B", "C")},
        external_atom_resolver=lambda _center, external: f"+{external['local_atom_name']}",
    )
    assert result["special_bond"] == []
    assert result["internal"][0]["atoms"] == ("A", "B", "C", "+HC")


def test_special_bond_boundary_is_retained_as_template():
    graph = aromatic_graph()
    result = infer_planarity_impropers(
        graph,
        {"A", "B", "C"},
        {name: name for name in ("A", "B", "C")},
    )
    assert result["internal"] == []
    assert result["unresolved"] == []
    assert result["special_bond"][0]["atoms"] == (
        "A",
        "B",
        "C",
        "<SPECIAL_BOND_ATOM>",
    )
