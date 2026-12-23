"""Mendelian discordance at aligned loci."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd

from lineage.reconstruction.encoding import _Calls
from lineage.reconstruction.mendel import _feasible, _unordered
from lineage.shared_dna import _genotypes, _is_strand_ambiguous


def _contributing_parents(
    child: _Calls, parents: Sequence[_Calls | None]
) -> tuple[_Calls | None, _Calls | None]:
    """Return the maternal and paternal blocks, interchangeable on autosomes."""
    if child.loci.chrom != "X":
        return parents[0], parents[1] if len(parents) == 2 else None

    # Alignment omits X for unknown sex and sets ploidy for every known role.
    by_copies: dict[int, _Calls] = {}
    for parent in parents:
        if parent is None:
            continue
        copies = parent.copies
        if copies in by_copies:
            return None, None
        by_copies[copies] = parent
    return by_copies.get(2), by_copies.get(1) if child.copies == 2 else None


def _find_discordant_snps(
    people: Mapping[str, Mapping[str, _Calls]], *, exclude_strand_ambiguous: bool
) -> pd.DataFrame:
    """Compare aligned blocks for a child followed by one or two parents."""
    child_blocks, *parent_blocks = people.values()
    columns = [f"genotype_{name}" for name in people]
    frames = []
    for chrom, child in child_blocks.items():
        parents = [blocks.get(chrom) for blocks in parent_blocks]
        mother, father = _contributing_parents(child, parents)
        if mother is None and father is None:
            continue
        copies = child.copies
        raw = _unordered(child.allowed) if copies == 2 else child.allowed
        discordant = _feasible(raw, mother, father, copies) == 0
        if not discordant.any():
            continue

        loci = child.loci
        frame = pd.DataFrame(
            {"chrom": chrom, "pos": loci.pos[discordant]},
            index=pd.Index(loci.rsid[discordant], name="rsid", dtype=str),
        )
        contributors = []
        for column, calls in zip(columns, (child, *parents), strict=True):
            if calls is None:
                frame[column] = None
            else:
                frame[column] = _genotypes(calls, frame.index, discordant)
                if calls in (child, mother, father):
                    contributors.append(column)
        if exclude_strand_ambiguous:
            frame = frame.loc[~_is_strand_ambiguous(frame, contributors)]
        frames.append(frame)

    dtypes = {"chrom": object, "pos": np.uint32, **dict.fromkeys(columns, object)}
    result = (
        pd.concat(frames)
        if frames
        else pd.DataFrame(
            index=pd.Index([], name="rsid", dtype=str), columns=list(dtypes)
        )
    )
    return result.astype(dtypes)
