"""Deprecated compatibility facade for the former system-181 membrane module."""

from .membrane_builder import *  # noqa: F401,F403
from .membrane_builder import (
    _crosslinker_endpoint_contract,
    build_all_atom_membrane,
    write_membrane_plan,
)

build_system181_all_atom_membrane = build_all_atom_membrane
write_system181_membrane_plan = write_membrane_plan
