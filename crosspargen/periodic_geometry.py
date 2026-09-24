from __future__ import annotations

from collections.abc import Iterable

import numpy as np


VALID_PBC_DIMENSIONS = {"xy", "xyz"}


def periodic_axes(dimensions: str) -> tuple[int, ...]:
    """Return Cartesian axis indices for an CrossParGen periodicity contract."""

    if dimensions not in VALID_PBC_DIMENSIONS:
        raise ValueError(
            f"Unsupported periodic dimensions {dimensions!r}; expected xy or xyz"
        )
    return tuple("xyz".index(axis) for axis in dimensions)


def mic_delta(
    first: np.ndarray,
    second: np.ndarray,
    box: np.ndarray | Iterable[float] | None,
    *,
    dimensions: str,
) -> np.ndarray:
    """Vector from *first* to the nearest periodic image of *second*."""

    delta = np.asarray(second, dtype=float) - np.asarray(first, dtype=float)
    if box is None:
        return delta
    lengths = np.asarray(tuple(box), dtype=float)
    if lengths.size < 3:
        raise ValueError("Periodic box must contain at least three lengths")
    for axis in periodic_axes(dimensions):
        length = float(lengths[axis])
        if length <= 1.0e-12:
            raise ValueError(f"Periodic box length on axis {axis} is not positive")
        delta[axis] -= round(float(delta[axis]) / length) * length
    return delta


def periodic_midpoint(
    first: np.ndarray,
    second: np.ndarray,
    box: np.ndarray | Iterable[float],
    *,
    dimensions: str,
) -> np.ndarray:
    """Midpoint of two points on an orthorhombic periodic cell."""

    lengths = np.asarray(tuple(box), dtype=float)
    midpoint = np.asarray(first, dtype=float) + 0.5 * mic_delta(
        first, second, lengths, dimensions=dimensions
    )
    for axis in periodic_axes(dimensions):
        midpoint[axis] %= lengths[axis]
    return midpoint


def wrap_coordinates(
    coordinates: np.ndarray,
    box: np.ndarray | Iterable[float],
    *,
    dimensions: str,
) -> np.ndarray:
    """Return a copy wrapped on only the requested periodic axes."""

    wrapped = np.asarray(coordinates, dtype=float).copy()
    lengths = np.asarray(tuple(box), dtype=float)
    for axis in periodic_axes(dimensions):
        wrapped[..., axis] %= lengths[axis]
    return wrapped
