"""Encode synthetic diploid observations for reconstruction tests."""

from __future__ import annotations

from collections.abc import Sequence

from lineage.reconstruction.encoding import _Calls
from lineage.types import Loci

BASES = "ACGT"


def call_mask(text: str) -> int:
    """Encode a pair such as AG, A., .. or G|A. A dot matches any base."""
    left, right = text.replace("|", "")
    orders = [(left, right)]
    if "|" not in text:
        orders.append((right, left))
    return sum(
        1 << (5 * i + j)
        for i, x in enumerate(BASES)
        for j, y in enumerate(BASES)
        if any(a in (x, ".") and b in (y, ".") for a, b in orders)
    )


def call_block(loci: Loci, row: Sequence[str]) -> _Calls:
    """Encode one call per locus, linking only markers with an asserted bar."""
    return _Calls(
        loci,
        [call_mask(text) for text in row],
        [7 if "|" in text else -1 for text in row],
        [[int(text != ".."), 4 if "|" in text else 0, 0] for text in row],
    )
