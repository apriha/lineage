"""Shared scalar validation for reconstruction."""

from __future__ import annotations

import numpy as np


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
