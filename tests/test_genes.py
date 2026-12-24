from __future__ import annotations

from contextlib import suppress

import pandas as pd

from lineage.genes import _compute_shared_genes


def _segments(*bounds: tuple[str, int, int]) -> pd.DataFrame:
    return pd.DataFrame(
        bounds,
        columns=["chrom", "start", "end"],
        index=pd.RangeIndex(1, len(bounds) + 1, name="segment"),
    )


def _annotations() -> pd.DataFrame:
    rows = pd.DataFrame(
        [
            ("single", "1", "-", 499, 500),
            ("left", "2", "+", 98, 200),
            ("later", "2", "-", 100, 200),
            ("exact", "2", "+", 99, 200),
            ("right", "2", "-", 100, 201),
            ("elsewhere", "3", "+", 100, 200),
        ],
        columns=["name", "chrom", "strand", "txStart", "txEnd"],
    ).set_index("name")
    return rows.assign(
        geneSymbol="G_" + rows.index,
        refseq="R_" + rows.index,
        proteinID="P_" + rows.index,
        description="Transcript " + rows.index,
    )


def test_transcript_containment_in_segment_order() -> None:
    segments = _segments(("2", 100, 200), ("1", 500, 500))
    annotations = _annotations()

    # On chromosome 2, [99, 200) contains starts 100 and 99 in annotation
    # order. Start 98 and end 201 each overhang by one base. Chromosome 3
    # is absent. On chromosome 1, base 500 alone is [499, 500).
    expected = annotations.loc[["later", "exact", "single"]]
    result = _compute_shared_genes(segments, annotations)

    pd.testing.assert_index_equal(result.index, expected.index)
    pd.testing.assert_frame_equal(result, expected, check_like=True)


def test_no_contained_transcripts() -> None:
    # Every chromosome 2 transcript includes base 200, beyond the end at 199.
    result = _compute_shared_genes(_segments(("2", 100, 199)), _annotations())
    assert result.shape == (0, 0)


def test_all_matching_transcripts_are_isolated() -> None:
    # [99, 201) contains both [100, 200) and [100, 201).
    segments = _segments(("2", 100, 201))
    annotations = _annotations().loc[["later", "right"]]
    expected = annotations.copy(deep=True)
    first = _compute_shared_genes(segments, annotations)
    second = _compute_shared_genes(segments, annotations)

    with suppress(TypeError, ValueError):
        first["txStart"].array[0] = 0

    pd.testing.assert_frame_equal(annotations, expected)
    pd.testing.assert_frame_equal(second, expected, check_like=True)
