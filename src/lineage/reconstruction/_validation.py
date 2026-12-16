"""Shared input validation for reconstruction."""

from __future__ import annotations

import numpy as np

from lineage.maps import GeneticMap
from lineage.reconstruction.pedigree import Pedigree


def _integer(value: object, label: str, minimum: int) -> int:
    """Return a Python integer at or above the given minimum."""
    # NumPy counts timedelta64 as an integer, even for durations with units.
    if isinstance(value, (bool, np.timedelta64)) or not isinstance(
        value, (int, np.integer)
    ):
        raise TypeError(f"{label} must be an integer")
    checked = int(value)
    if checked < minimum:
        raise ValueError(f"{label} must be at least {minimum}")
    return checked


def _check_pedigree(value: object) -> None:
    """Require a Pedigree input."""
    if not isinstance(value, Pedigree):
        raise TypeError("pedigree must be a Pedigree")


def _check_genetic_map(value: object) -> None:
    """Require a GeneticMap input."""
    if not isinstance(value, GeneticMap):
        raise TypeError("genetic_map must be a GeneticMap")
