"""Look up gene annotations for shared DNA segments."""

from __future__ import annotations

import pandas as pd


def _compute_shared_genes(
    shared_dna: pd.DataFrame, annotations: pd.DataFrame
) -> pd.DataFrame:
    """Return matching transcripts in segment order, or a columnless empty table.

    Parameters
    ----------
    shared_dna : pandas.DataFrame
        Segments with 1-based inclusive start and end positions in bp.
    annotations : pandas.DataFrame
        UCSC transcripts with 0-based, half-open txStart and txEnd coordinates.
    """
    columns = [
        "geneSymbol",
        "chrom",
        "strand",
        "txStart",
        "txEnd",
        "refseq",
        "proteinID",
        "description",
    ]
    matches: list[pd.DataFrame] = []
    for segment in shared_dna.itertuples():
        genes = annotations.loc[
            (annotations["chrom"] == segment.chrom)
            & (annotations["txStart"] >= segment.start)
            & (annotations["txEnd"] <= segment.end)
        ].copy()
        genes = genes[columns]
        if not genes.empty:
            matches.append(genes)

    return pd.concat(matches, sort=True) if matches else pd.DataFrame()
