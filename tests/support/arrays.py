"""Assertions for stored NumPy arrays."""

from __future__ import annotations

import numpy as np
import pytest


def assert_read_only(array: np.ndarray, *, immutable: bool = True) -> None:
    """Check the array and its bases, including immutable backing storage if required."""
    assert isinstance(array, np.ndarray)
    with pytest.raises(ValueError):
        array[...] = array.copy()
    while isinstance(array, np.ndarray):
        assert not array.flags.writeable
        if immutable:
            with pytest.raises(ValueError):
                array.setflags(write=True)
        array = array.base
    if immutable:
        assert isinstance(array, bytes)
    elif array is not None:
        assert memoryview(array).readonly
