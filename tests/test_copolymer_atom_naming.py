from rdkit import Chem

from crosspargen.copolymer_input import (
    InstanceSpec,
    _assign_residue_local_names,
    _ordinary_instances,
    assemble_model,
    normalize_ports,
)
from crosspargen.cu_state_typing import _assemble_model_topology_only


def _named_atoms(smiles: str, *, slot: int) -> list[str]:
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for atom in molecule.GetAtoms():
        atom.SetProp("_xpoly_residue_instance", "R1_CRU")
        atom.SetProp("_xpoly_project_role", "retained")
        atom.SetProp("_xpoly_component", f"CU{slot}")
        atom.SetProp("_xpoly_component_smiles", smiles)
        atom.SetIntProp("_xpoly_component_slot", slot)
    _assign_residue_local_names(molecule)
    return [atom.GetProp("_xpoly_local_name") for atom in molecule.GetAtoms()]


def test_residue_atom_names_are_pdb_safe_unique_and_deterministic() -> None:
    first = _named_atoms("CCCCCCCCCCCCCCC", slot=12)
    second = _named_atoms("CCCCCCCCCCCCCCC", slot=12)

    assert first == second
    assert len(first) == len(set(first))
    assert all(1 <= len(name) <= 4 for name in first)
    assert any(any(character in "ABCDEF" for character in name[1:]) for name in first)


def test_short_legacy_atom_names_remain_readable() -> None:
    names = _named_atoms("CC", slot=0)

    assert names[:2] == ["C01", "C02"]


def test_assembled_repeat_uses_element_aware_polymer_port_names() -> None:
    component = normalize_ports(
        "[*]C(=O)OCCCCCCO[*]", expected_ports=2, component_id="ester_repeat"
    )
    molecule = assemble_model(
        [InstanceSpec("CU", component, "CU_NORMAL", 1, "retained", "CU", 0)],
        [],
        model_name="port_name_test",
        port_caps={("CU", 1): "CH3", ("CU", 2): "CH3"},
    )
    names = {
        atom.GetProp("_xpoly_local_name")
        for atom in molecule.GetAtoms()
        if atom.GetAtomicNum() != 1
    }

    assert "CPL" in names
    assert "OPR" in names


def test_one_atom_repeat_keeps_one_unambiguous_atom_name() -> None:
    component = normalize_ports("[*]C[*]", expected_ports=2, component_id="one_atom")
    molecule = assemble_model(
        [InstanceSpec("CU", component, "CU_NORMAL", 1, "retained", "CU", 0)],
        [],
        model_name="shared_port_test",
    )
    carbon = next(atom for atom in molecule.GetAtoms() if atom.GetAtomicNum() == 6)

    assert carbon.GetProp("_xpoly_local_name") == "C01"


def test_typing_neighborhood_uses_the_same_polymer_port_names() -> None:
    component = normalize_ports(
        "[*]C(=O)OCCCCCCO[*]", expected_ports=2, component_id="ester_repeat"
    )
    instances, connections, _projections = _ordinary_instances(
        "POLYMER", [component], chain_cu_sequence=[0, 0, 0]
    )
    molecule = _assemble_model_topology_only(
        instances, connections, model_name="typing_port_name_test"
    )
    by_instance = {}
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        by_instance.setdefault(atom.GetProp("_xpoly_instance"), set()).add(
            atom.GetProp("_xpoly_local_name")
        )

    assert all("CPL" in names and "OPR" in names for names in by_instance.values())


def test_equivalent_cus_share_nonport_atom_names_across_block_indices() -> None:
    component0 = normalize_ports(
        "[*]C(=O)OCCCCCCO[*]", expected_ports=2, component_id="CU0"
    )
    component16 = normalize_ports(
        "[*]C(=O)OCCCCCCO[*]", expected_ports=2, component_id="CU16"
    )
    instances, connections, _projections = _ordinary_instances(
        "MULTIBLOCK",
        [component0] * 16 + [component16],
        chain_cu_sequence=[0, 16],
    )
    molecule = _assemble_model_topology_only(
        instances, connections, model_name="equivalent_cu_name_test"
    )
    names_by_component = {}
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        names_by_component.setdefault(atom.GetProp("_xpoly_component"), []).append(
            atom.GetProp("_xpoly_local_name")
        )

    assert sorted(names_by_component["CU0"]) == sorted(names_by_component["CU16"])
