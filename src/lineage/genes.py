"""Look up gene annotations for shared DNA segments."""

from __future__ import annotations

from typing import cast

import pandas as pd


def _compute_shared_genes(
    shared_dna: pd.DataFrame, annotations: pd.DataFrame
) -> pd.DataFrame:
    """Return transcripts fully contained in each shared DNA segment.

    Matches follow segment order and retain their original transcript bounds.
    If no transcripts match, the result is a columnless empty table.

    Parameters
    ----------
    shared_dna : pandas.DataFrame
        Segments with 1-based inclusive start and end positions in bp.
    annotations : pandas.DataFrame
        UCSC transcripts with 0-based, half-open txStart and txEnd coordinates [1]_.

    References
    ----------
    .. [1] UCSC Genome Browser (2016). The UCSC Genome Browser Coordinate
       Counting Systems. UCSC Genome Browser Blog, table 1.
       https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/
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
            & (annotations["txStart"] >= cast(int, segment.start) - 1)
            & (annotations["txEnd"] <= segment.end)
        ].copy()
        genes = genes[columns]
        if not genes.empty:
            matches.append(genes)

    return pd.concat(matches, sort=True) if matches else pd.DataFrame()
