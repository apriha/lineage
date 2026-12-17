from __future__ import annotations

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from lineage.maps import GeneticMap
from lineage.results import SharedDNA
from lineage.shared_dna import (
    _ExcludeRegions,
    _keep_strand_unambiguous,
    find_shared_dna,
)
from lineage.types import Sex


@pytest.fixture
def frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    first = pd.DataFrame(
        {"chrom": "1", "pos": range(1_000_000, 6_000_000, 1_000_000), "genotype": "AA"},
        index=pd.Index(["rs1", "rs2", "rs3", "rs4", "rs5"], name="rsid"),
    )
    second = first.copy()
    second.loc["rs3", "genotype"] = "CC"
    return first, second


def test_shared_dna_stitches_and_owns_result(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    originals = tuple(frame.copy() for frame in frames)
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (Sex.MALE, Sex.FEMALE),
        GeneticMap.uniform(chromosomes=["1"]),
        cm_threshold=0.75,
        snp_threshold=2,
    )
    expected = pd.DataFrame(
        {
            "chrom": ["1"],
            "start": [1_000_000],
            "end": [5_000_000],
            "cMs": [4.0],
            "snps": [5],
        },
        index=pd.Index([1], name="segment"),
    )
    assert result.individuals == ("C1", "C2")
    assert result.total_cm == pytest.approx(8.0)
    assert_frame_equal(result.one_chrom, expected)
    assert_frame_equal(result.two_chrom, expected)
    assert result.discrepant_snps.to_dict("records") == [
        {"chrom": "1", "pos": 3_000_000, "rsid": "rs3"}
    ]
    for frame, original in zip(frames, originals, strict=True):
        assert_frame_equal(frame, original)

    for name, index_value in (
        ("one_chrom", 1),
        ("two_chrom", 1),
        ("discrepant_snps", 0),
    ):
        exposed_index = getattr(result, name).index.to_numpy()
        exposed_index.setflags(write=True)
        exposed_index[0] = 99
        assert getattr(result, name).index.to_numpy().tolist() == [index_value]

    exposed = result.one_chrom
    values = exposed["start"].to_numpy()
    values.setflags(write=True)
    values[0] = 7
    exposed.columns = ["a", "b", "c", "d", "e"]
    frames[0].loc["rs3", "pos"] = 3
    assert_frame_equal(result.one_chrom, expected)
    assert result.discrepant_snps.loc[0, "pos"] == 3_000_000
    assert result.parameters["genetic_map"] == "uniform"
    assert result.parameters["genetic_map_sha256"] is None
    with pytest.raises(TypeError):
        result.parameters["snp_threshold"] = 8


def test_keep_filter_drops_locus(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    genetic_map = GeneticMap.uniform(chromosomes=["1"])

    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        return df["genotype0"] == df["genotype1"]

    filtered = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        genetic_map,
        cm_threshold=0.75,
        snp_threshold=2,
        filters=[keep],
    )
    assert (
        filtered.one_chrom["snps"].tolist()
        == filtered.two_chrom["snps"].tolist()
        == [4]
    )
    assert filtered.discrepant_snps.empty


def test_shared_dna_requires_a_chromosome_map(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    with pytest.raises(ValueError, match="^No objects to concatenate$"):
        find_shared_dna(
            frames,
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["2"]),
            cm_threshold=0.75,
            snp_threshold=2,
        )


def test_shared_dna_snapshots_constructor_inputs() -> None:
    segments = pd.DataFrame({"cMs": [1.0]}, index=pd.RangeIndex(1, 2, name="segment"))
    discrepancies = pd.DataFrame(
        {"chrom": pd.Categorical(["1"]), "pos": [3_000_000], "rsid": ["rs3"]}
    )
    filter_names = ["keep"]
    parameters = {"snp_threshold": 2, "filters": filter_names}
    result = SharedDNA(
        individuals=("C1", "C2"),
        one_chrom=segments,
        two_chrom=segments,
        discrepant_snps=discrepancies,
        one_chrom_rsids=pd.Index(["rs3"], name="rsid"),
        two_chrom_rsids=pd.Index(["rs3"], name="rsid"),
        parameters=parameters,
    )
    source_index = segments.index.to_numpy()
    source_index.setflags(write=True)
    source_index[0] = 99
    parameters["snp_threshold"] = 3
    filter_names.append("extra")
    for frame in (discrepancies, result.discrepant_snps):
        categories = frame["chrom"].cat.categories.to_numpy()
        categories.setflags(write=True)
        categories[0] = "2"
    assert result.one_chrom.index.to_numpy().tolist() == [1]
    assert result.parameters["snp_threshold"] == 2
    assert result.parameters["filters"] == ("keep",)
    assert result.discrepant_snps["chrom"].tolist() == ["1"]


def test_custom_filter_can_retain_its_frame(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    retained = []

    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        retained.append(df)
        return pd.Series(True, index=df.index)

    find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        cm_threshold=0.75,
        snp_threshold=2,
        filters=[keep],
    )
    (filtered,) = retained
    filtered["pos"].array[0] = 2
    filtered["chrom"].array[0] = "2"
    filtered["genotype0"].array[0] = "CC"
    assert frames[0].loc["rs1"].to_dict() == {
        "chrom": "1",
        "pos": 1_000_000,
        "genotype": "AA",
    }


@pytest.fixture
def repeated_rsid_frames(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    extra = pd.DataFrame(
        {"chrom": ["2"], "pos": [8_000_000], "genotype": ["AA"]},
        index=pd.Index(["rs3"], name="rsid"),
    )
    return pd.concat([frames[0], extra]), frames[1]


def test_discrepancy_identifies_the_chromosome(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    result = find_shared_dna(
        repeated_rsid_frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1", "2"]),
        cm_threshold=0.75,
        snp_threshold=2,
    )
    assert result.discrepant_snps.to_dict("records") == [
        {"chrom": "1", "pos": 3_000_000, "rsid": "rs3"}
    ]


def test_region_filters_combine_and_break_matching_runs(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    first_region = ("1", 3_000_000, 3_000_000)
    second_region = ("2", 3_000_000, 3_000_000)
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        cm_threshold=0.75,
        snp_threshold=2,
        filters=[_ExcludeRegions((first_region,)), _ExcludeRegions((second_region,))],
    )
    assert result.one_chrom.empty
    assert result.two_chrom.empty
    assert result.discrepant_snps.empty
    assert result.parameters["exclude_regions"] == (first_region, second_region)


@pytest.mark.parametrize("reverse", [False, True])
def test_region_exclusion_retains_a_break_rejected_by_a_custom_mask(
    frames: tuple[pd.DataFrame, pd.DataFrame],
    reverse: bool,
) -> None:
    def drop_middle(df: pd.DataFrame) -> pd.Series[bool]:
        return df["pos"] != 3_000_000

    filters = (_ExcludeRegions((("1", 3_000_000, 3_000_000),)), drop_middle)
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        cm_threshold=0.75,
        snp_threshold=2,
        filters=filters[::-1] if reverse else filters,
    )
    assert result.one_chrom.empty
    assert result.two_chrom.empty
    assert result.discrepant_snps.empty


@pytest.mark.parametrize("reverse", [False, True])
def test_filters_share_common_rows_and_strand_removal_takes_precedence(
    frames: tuple[pd.DataFrame, pd.DataFrame],
    reverse: bool,
) -> None:
    for frame in frames:
        frame.loc["rs3", "genotype"] = "AT"

    expected_rsids = ["rs1", "rs2", "rs3", "rs4", "rs5"]

    def through_fourth(df: pd.DataFrame) -> pd.Series[bool]:
        assert df.index.tolist() == expected_rsids
        return (df["pos"] <= df["pos"].iloc[3]).iloc[::-1]

    def drop_second(df: pd.DataFrame) -> pd.Series[bool]:
        assert df.index.tolist() == expected_rsids
        return df["pos"] != df["pos"].iloc[1]

    digest = "1c" * 32
    genetic_map = GeneticMap.from_frames(
        "uniform comparison",
        GeneticMap.uniform(chromosomes=["1"]).tables,
        sha256=digest,
    )
    regions = (("1", 3_000_000, 3_000_000),)
    filters = (
        through_fourth,
        _keep_strand_unambiguous,
        _ExcludeRegions(regions),
        drop_second,
    )
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        genetic_map,
        cm_threshold=0.25,
        snp_threshold=1,
        filters=filters[::-1] if reverse else filters,
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert segments[["start", "end", "snps"]].to_numpy().tolist() == [
            [1_000_000, 4_000_000, 2]
        ]
    assert result.total_cm == pytest.approx(6.0)
    assert result.discrepant_snps.empty
    assert result.parameters == {
        "cm_threshold": 0.25,
        "snp_threshold": 1,
        "filters": ("drop_second", "through_fourth")
        if reverse
        else ("through_fourth", "drop_second"),
        "exclude_regions": regions,
        "exclude_strand_ambiguous": True,
        "genetic_map": "uniform comparison",
        "genetic_map_sha256": digest,
    }


@pytest.mark.parametrize(
    ("reorder", "drop_both", "expected_snps"),
    [(False, False, 5), (True, False, 5), (True, True, 4)],
)
def test_filter_mask_with_repeated_rsids(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
    reorder: bool,
    drop_both: bool,
    expected_snps: int,
) -> None:
    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        if drop_both:
            return pd.Series(df.index != "rs3", index=df.index).iloc[::-1]
        if reorder:
            return pd.Series(True, index=df.index).iloc[::-1]
        # In frame order, the two rs3 rows can have different calls.
        return df["chrom"] == "1"

    result = find_shared_dna(
        repeated_rsid_frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1", "2"]),
        cm_threshold=0.75,
        snp_threshold=3,
        filters=[keep],
    )
    assert result.one_chrom["snps"].tolist() == [expected_snps]
    assert result.two_chrom["snps"].tolist() == [expected_snps]


def test_reordered_filter_mask_rejects_conflicting_calls(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        return (df["chrom"] == "1").iloc[::-1]

    with pytest.raises(ValueError, match="reordered filter mask has conflicting calls"):
        find_shared_dna(
            repeated_rsid_frames,
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["1", "2"]),
            cm_threshold=0.75,
            snp_threshold=3,
            filters=[keep],
        )
