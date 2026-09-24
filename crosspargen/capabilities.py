from __future__ import annotations

from dataclasses import asdict, dataclass
from enum import Enum
from typing import Any


CAPABILITY_SCHEMA_VERSION = 2


class StableEnum(str, Enum):
    def __str__(self) -> str:
        return self.value


class ArchitectureMode(StableEnum):
    SINGLE_CRU = "single_cru"
    ORDERED_MULTIBLOCK = "ordered_multiblock"


class ReactionMode(StableEnum):
    NON_CROSSLINKED = "non_crosslinked"
    RESIDUE_REPLACEMENT_SPECBOND = "residue_replacement_specbond"


class ForceFieldBackend(StableEnum):
    FOYER_GROMACS_OPLSAA = "foyer_gromacs_oplsaa"
    LIGPARGEN_FULL = "ligpargen_full"
    BOSS_DIRECT = "boss_direct"


class GeometryMode(StableEnum):
    FORCEFIELD_PACKAGE = "forcefield_package"
    SINGLE_CHAIN = "single_chain"
    DRY_2D_MEMBRANE = "dry_2d_membrane"
    PERIODIC_3D_BULK = "periodic_3d_bulk"


@dataclass(frozen=True)
class CapabilitySelection:
    architecture: ArchitectureMode
    reaction: ReactionMode
    force_field: ForceFieldBackend
    geometry: GeometryMode


@dataclass(frozen=True)
class CapabilityDecision:
    schema_version: int
    selection: CapabilitySelection
    accepted: bool
    support_level: str
    blockers: tuple[str, ...]
    caveats: tuple[str, ...]

    def to_payload(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["selection"] = {
            key: str(value) for key, value in asdict(self.selection).items()
        }
        payload["blockers"] = list(self.blockers)
        payload["caveats"] = list(self.caveats)
        return payload


def architecture_mode(value: str) -> ArchitectureMode:
    if value == "ordered_multiblock":
        return ArchitectureMode.ORDERED_MULTIBLOCK
    if value in {"legacy_single_cru", "single_cru"}:
        return ArchitectureMode.SINGLE_CRU
    raise ValueError(f"Unsupported architecture mode: {value!r}")


def reaction_mode(value: str) -> ReactionMode:
    if value in {"ordinary_polymer", "non_crosslinked"}:
        return ReactionMode.NON_CROSSLINKED
    if value in {"crosslinked_polymer", "residue_replacement_specbond"}:
        return ReactionMode.RESIDUE_REPLACEMENT_SPECBOND
    raise ValueError(f"Unsupported reaction/polymer mode: {value!r}")


def force_field_backend(value: str) -> ForceFieldBackend:
    aliases = {
        "gromacs-oplsaa": ForceFieldBackend.FOYER_GROMACS_OPLSAA,
        "foyer_gromacs_oplsaa": ForceFieldBackend.FOYER_GROMACS_OPLSAA,
        "ligpargen-full": ForceFieldBackend.LIGPARGEN_FULL,
        "ligpargen_full": ForceFieldBackend.LIGPARGEN_FULL,
        "boss-direct": ForceFieldBackend.BOSS_DIRECT,
        "boss_direct": ForceFieldBackend.BOSS_DIRECT,
    }
    try:
        return aliases[value]
    except KeyError as exc:
        raise ValueError(f"Unsupported force-field backend: {value!r}") from exc


def geometry_mode(
    *,
    chains: int | None,
    cus_per_chain: int | None,
    requested: str | None = None,
) -> GeometryMode:
    if requested is not None:
        aliases = {
            "dry2d": GeometryMode.DRY_2D_MEMBRANE,
            "dry_2d_membrane": GeometryMode.DRY_2D_MEMBRANE,
            "bulk3d": GeometryMode.PERIODIC_3D_BULK,
            "periodic_3d_bulk": GeometryMode.PERIODIC_3D_BULK,
        }
        try:
            return aliases[requested]
        except KeyError as exc:
            raise ValueError(f"Unsupported geometry mode: {requested!r}") from exc
    if chains is not None:
        return GeometryMode.DRY_2D_MEMBRANE
    if cus_per_chain is not None:
        return GeometryMode.SINGLE_CHAIN
    return GeometryMode.FORCEFIELD_PACKAGE


def evaluate_capability(selection: CapabilitySelection) -> CapabilityDecision:
    blockers: list[str] = []
    caveats: list[str] = []
    support_level = "validated"

    if selection.force_field is ForceFieldBackend.BOSS_DIRECT:
        support_level = "experimental"
        caveats.append(
            "boss_direct_requires_local_boss_5_1_and_explicit_xpoly_resp_before_production"
        )

    if (
        selection.reaction is ReactionMode.RESIDUE_REPLACEMENT_SPECBOND
        and selection.geometry is GeometryMode.SINGLE_CHAIN
    ):
        blockers.append(
            "crosslinked_single_chain_geometry_is_not_a_supported_target"
        )
    if (
        selection.reaction is ReactionMode.NON_CROSSLINKED
        and selection.geometry is GeometryMode.PERIODIC_3D_BULK
    ):
        blockers.append(
            "non_crosslinked_periodic_3d_bulk_finalization_is_not_yet_validated"
        )
    return CapabilityDecision(
        schema_version=CAPABILITY_SCHEMA_VERSION,
        selection=selection,
        accepted=not blockers,
        support_level="unsupported" if blockers else support_level,
        blockers=tuple(blockers),
        caveats=tuple(caveats),
    )


def selection_from_input(
    *,
    architecture: str,
    polymer_mode: str,
    backend: str,
    chains: int | None,
    cus_per_chain: int | None,
    geometry: str | None = None,
) -> CapabilitySelection:
    return CapabilitySelection(
        architecture=architecture_mode(architecture),
        reaction=reaction_mode(polymer_mode),
        force_field=force_field_backend(backend),
        geometry=geometry_mode(
            chains=chains, cus_per_chain=cus_per_chain, requested=geometry
        ),
    )


def capability_matrix() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for architecture in ArchitectureMode:
        for reaction in ReactionMode:
            for backend in ForceFieldBackend:
                for geometry in GeometryMode:
                    selection = CapabilitySelection(
                        architecture=architecture,
                        reaction=reaction,
                        force_field=backend,
                        geometry=geometry,
                    )
                    rows.append(evaluate_capability(selection).to_payload())
    return rows
