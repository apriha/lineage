from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from lineage.maps import GeneticMap
from lineage.reconstruction.encoding import align, encode
from lineage.results import SharedDNA
from lineage.shared_dna import (
    _ExcludeRegions,
    _keep_strand_unambiguous,
)
from lineage.shared_dna import (
    find_shared_dna as _find_shared_dna,
)
from lineage.types import Sex


def find_shared_dna(
    frames,
    names,
    sexes,
    genetic_map,
    *,
    max_gap_cm=1.0,
    max_gap_bp=1_000_000,
    **options,
):
    by_name = dict(zip(names, sexes, strict=True))
    people = {
        name: encode(frame, sex=by_name[name])[0]
        for name, frame in zip(names, frames, strict=True)
    }
    return _find_shared_dna(
        align(people, sexes=by_name),
        genetic_map,
        max_gap_cm=max_gap_cm,
        max_gap_bp=max_gap_bp,
        **options,
    )


@pytest.fixture
def frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    first = pd.DataFrame(
        {"chrom": "1", "pos": range(1_000_000, 6_000_000, 1_000_000), "genotype": "AA"},
        index=pd.Index(["rs1", "rs2", "rs3", "rs4", "rs5"], name="rsid"),
    )
    second = first.copy()
    second.loc["rs3", "genotype"] = "CC"
    return first, second


def test_shared_dna_breaks_at_contradiction_and_owns_result(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    originals = tuple(frame.copy() for frame in frames)
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (Sex.MALE, Sex.FEMALE),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.75,
        min_segment_snps=2,
    )
    expected = pd.DataFrame(
        {
            "chrom": ["1", "1"],
            "start": pd.Series([1_000_000, 4_000_000], dtype="uint32", index=[1, 2]),
            "end": pd.Series([2_000_000, 5_000_000], dtype="uint32", index=[1, 2]),
            "cMs": [1.0, 1.0],
            "snps": [2, 2],
        },
        index=pd.RangeIndex(1, 3, name="segment"),
    )
    assert result.individuals == ("C1", "C2")
    assert result.total_cm == pytest.approx(4.0)
    assert result.callable_cm == pytest.approx(4.0)
    assert_frame_equal(result.one_chrom, expected)
    assert_frame_equal(result.two_chrom, expected)
    assert result.discrepant_snps.empty
    for frame, original in zip(frames, originals, strict=True):
        assert_frame_equal(frame, original)

    for name in ("one_chrom", "two_chrom"):
        exposed_index = getattr(result, name).index.to_numpy()
        exposed_index.setflags(write=True)
        exposed_index[0] = 99
        assert getattr(result, name).index.to_numpy().tolist() == [1, 2]

    exposed = result.one_chrom
    values = exposed["start"].to_numpy()
    values.setflags(write=True)
    values[0] = 7
    exposed.columns = ["a", "b", "c", "d", "e"]
    frames[0].loc["rs3", "pos"] = 3
    assert_frame_equal(result.one_chrom, expected)
    assert result.parameters["genetic_map"] == "uniform"
    assert result.parameters["genetic_map_sha256"] is None
    with pytest.raises(TypeError):
        result.parameters["min_segment_snps"] = 8


def test_keep_filter_drops_locus(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    genetic_map = GeneticMap.uniform(chromosomes=["1"])

    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        return df["genotype0"] == df["genotype1"]

    def compare(filters=()):
        return find_shared_dna(
            frames,
            ("C1", "C2"),
            (None, None),
            genetic_map,
            min_subsegment_cm=0.75,
            min_segment_snps=2,
            filters=filters,
        )

    assert compare().callable_cm == pytest.approx(4.0)
    filtered = compare([keep])
    assert filtered.callable_cm == pytest.approx(2.0)
    assert (
        filtered.one_chrom["snps"].tolist()
        == filtered.two_chrom["snps"].tolist()
        == [2, 2]
    )
    assert filtered.discrepant_snps.empty


def test_shared_dna_requires_a_chromosome_map(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    with pytest.raises(ValueError, match="has no map for jointly called regions 1"):
        find_shared_dna(
            frames,
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["2"]),
            min_subsegment_cm=0.75,
            min_segment_snps=2,
        )


def test_shared_dna_snapshots_constructor_inputs() -> None:
    segments = pd.DataFrame({"cMs": [1.0]}, index=pd.RangeIndex(1, 2, name="segment"))
    discrepancies = pd.DataFrame(
        {"chrom": pd.Categorical(["1"]), "pos": [3_000_000], "rsid": ["rs3"]}
    )
    filter_names = ["keep"]
    parameters = {"min_segment_snps": 2, "filters": filter_names}
    result = SharedDNA(
        individuals=("C1", "C2"),
        one_chrom=segments,
        two_chrom=segments,
        discrepant_snps=discrepancies,
        one_chrom_rsids=pd.Index(["rs3"], name="rsid"),
        two_chrom_rsids=pd.Index(["rs3"], name="rsid"),
        parameters=parameters,
        callable_cm=1.0,
    )
    source_index = segments.index.to_numpy()
    source_index.setflags(write=True)
    source_index[0] = 99
    parameters["min_segment_snps"] = 3
    filter_names.append("extra")
    exposed_index = result.discrepant_snps.index.to_numpy()
    exposed_index.setflags(write=True)
    exposed_index[0] = 99
    assert result.discrepant_snps.index.to_numpy().tolist() == [0]
    for frame in (discrepancies, result.discrepant_snps):
        categories = frame["chrom"].cat.categories.to_numpy()
        categories.setflags(write=True)
        categories[0] = "2"
    assert result.one_chrom.index.to_numpy().tolist() == [1]
    assert result.parameters["min_segment_snps"] == 2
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
        min_subsegment_cm=0.75,
        min_segment_snps=2,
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
    return tuple(pd.concat([frame, extra]) for frame in frames)


def test_repeated_rsid_preserves_positions(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    frames = tuple(
        frame.assign(pos=frame["pos"] // 4) for frame in repeated_rsid_frames
    )
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1", "2"]),
        min_subsegment_cm=0.25,
        min_segment_snps=2,
    )
    for segments, rsids in zip(
        (result.one_chrom, result.two_chrom), result._legacy_rsids(), strict=True
    ):
        assert segments[["chrom", "start", "end", "snps"]].values.tolist() == [
            ["1", 250_000, 1_250_000, 4]
        ]
        assert rsids.tolist() == ["rs3"]
    assert result.discrepant_snps.to_dict("records") == [
        {"chrom": "1", "pos": 750_000, "rsid": "rs3"}
    ]


@pytest.mark.parametrize(
    ("key", "rename", "message"),
    [
        ("1", {"rs1": "alt1"}, "Align the calls on chromosome 1"),
        ("2", {}, "Calls keyed as chromosome 2 have loci on 1"),
    ],
)
def test_direct_matcher_rejects_mismatched_axes(frames, key, rename, message):
    frame = frames[0]
    first, second = (
        encode(candidate, sex=None)[0]
        for candidate in (frame, frame.rename(index=rename))
    )
    with pytest.raises(ValueError, match=message):
        _find_shared_dna(
            {"C1": first, "C2": {key: second["1"]}},
            GeneticMap.uniform(chromosomes=["1", "2"]),
            min_subsegment_cm=0.75,
            min_segment_snps=2,
            max_gap_cm=1.0,
            max_gap_bp=1_000_000,
        )


def test_region_filters_combine_and_break_matching_runs(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    first = frames[0]
    frame = pd.concat([first, first.assign(chrom="2")])
    regions = (("1", 3_000_000, 3_000_000), ("2", 3_000_000, 3_000_000))
    filters = [_ExcludeRegions((region,)) for region in regions]

    for selected, expected, callable_cm in (
        (filters[:1], [("1", 2), ("1", 2), ("2", 5)], 6.0),
        (filters[1:], [("1", 5), ("2", 2), ("2", 2)], 6.0),
        (filters, [("1", 2), ("1", 2), ("2", 2), ("2", 2)], 4.0),
    ):
        result = find_shared_dna(
            (frame, frame),
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["1", "2"]),
            min_subsegment_cm=0.75,
            min_segment_snps=2,
            filters=selected,
        )
        for segments in (result.one_chrom, result.two_chrom):
            assert (
                list(segments[["chrom", "snps"]].itertuples(index=False, name=None))
                == expected
            )
        assert result.callable_cm == pytest.approx(callable_cm)
        assert result.discrepant_snps.empty
        assert result.parameters["exclude_regions"] == tuple(
            keep.regions[0] for keep in selected
        )


@pytest.mark.parametrize("reverse", [False, True])
def test_region_exclusion_retains_a_break_rejected_by_a_custom_mask(
    frames: tuple[pd.DataFrame, pd.DataFrame],
    reverse: bool,
) -> None:
    for frame in frames:
        frame["pos"] //= 4

    def drop_middle(df: pd.DataFrame) -> pd.Series[bool]:
        return df["pos"] != 750_000

    filters = (_ExcludeRegions((("1", 750_000, 750_000),)), drop_middle)
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.25,
        min_segment_snps=2,
        filters=filters[::-1] if reverse else filters,
    )
    assert result.one_chrom["snps"].tolist() == [2, 2]
    assert result.two_chrom["snps"].tolist() == [2, 2]
    assert result.discrepant_snps.empty
    assert result.callable_cm == pytest.approx(0.5)


@pytest.mark.parametrize("reverse", [False, True])
def test_filters_share_common_rows_and_intersect(
    frames: tuple[pd.DataFrame, pd.DataFrame],
    reverse: bool,
) -> None:
    for frame in frames:
        frame["pos"] //= 4
        frame.loc["rs3", "genotype"] = "AT"

    frames = (frames[0], frames[1].rename(index={"rs1": "alt1"}))
    expected_rsids = ["alt1;rs1", "rs2", "rs3", "rs4", "rs5"]

    def check_and_mutate(df: pd.DataFrame) -> None:
        assert df.index.tolist() == expected_rsids
        assert df.loc["alt1;rs1", "genotype0"] == "AA"
        df.loc["alt1;rs1", "genotype0"] = "TT"

    def through_fourth(df: pd.DataFrame) -> pd.Series[bool]:
        check_and_mutate(df)
        return (df["pos"] <= df["pos"].iloc[3]).iloc[::-1]

    def drop_second(df: pd.DataFrame) -> pd.Series[bool]:
        check_and_mutate(df)
        return df["pos"] != df["pos"].iloc[1]

    digest = "1c" * 32
    genetic_map = GeneticMap.from_frames(
        "uniform comparison",
        GeneticMap.uniform(chromosomes=["1"]).tables,
        sha256=digest,
    )
    regions = (("1", 875_000, 875_000),)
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
        min_subsegment_cm=0.0,
        min_segment_snps=1,
        filters=filters[::-1] if reverse else filters,
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert segments[["start", "end", "snps"]].values.tolist() == [
            [250_000, 250_000, 1],
            [1_000_000, 1_000_000, 1],
        ]
    assert result.total_cm == 0.0
    assert result.discrepant_snps.empty
    assert result.parameters == {
        "min_subsegment_cm": 0.0,
        "min_segment_snps": 1,
        "max_gap_cm": 1.0,
        "max_gap_bp": 1_000_000,
        "min_segment_cm": None,
        "skipped_regions": (),
        "filters": ("drop_second", "through_fourth")
        if reverse
        else ("through_fourth", "drop_second"),
        "exclude_regions": regions,
        "exclude_strand_ambiguous": True,
        "genetic_map": "uniform comparison",
        "genetic_map_sha256": digest,
    }


@pytest.mark.parametrize(
    ("reorder", "drop_both", "expected_chroms"),
    [
        (False, False, ["1"] * 4),
        (True, False, ["1"] * 4 + ["2"]),
        (True, True, ["1"] * 4),
    ],
)
def test_filter_mask_with_repeated_rsids(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
    reorder: bool,
    drop_both: bool,
    expected_chroms: list[str],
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
        min_subsegment_cm=0,
        min_segment_snps=1,
        filters=[keep],
    )
    assert (
        result.one_chrom["chrom"].repeat(result.one_chrom["snps"]).tolist()
        == expected_chroms
    )
    assert (
        result.two_chrom["chrom"].repeat(result.two_chrom["snps"]).tolist()
        == expected_chroms
    )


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
            min_subsegment_cm=0.75,
            min_segment_snps=3,
            filters=[keep],
        )


def test_partial_map_skips_unmapped_chromosome(
    repeated_rsid_frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    result = find_shared_dna(
        repeated_rsid_frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.75,
        min_segment_snps=2,
    )
    assert result.parameters["skipped_regions"] == ("2",)
    assert result.callable_cm == pytest.approx(4)
    assert result.one_chrom["chrom"].tolist() == ["1", "1"]


def test_constant_map_fails_positive_length(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.from_frames(
            "constant", {"1": pd.DataFrame({"pos": [1], "rate": [0], "map": [100.0]})}
        ),
        min_subsegment_cm=1e-15,
        min_segment_snps=1,
    )
    assert result.one_chrom.empty
    assert result.two_chrom.empty


def test_nullable_keep_mask_drops_na(
    frames: tuple[pd.DataFrame, pd.DataFrame],
) -> None:
    def keep(df: pd.DataFrame) -> pd.Series[bool]:
        return pd.Series(
            [True, True, pd.NA, True, True], index=df.index, dtype="boolean"
        )

    result = find_shared_dna(
        frames,
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.75,
        min_segment_snps=2,
        filters=[keep],
    )
    assert result.callable_cm == pytest.approx(2.0)
    assert result.one_chrom["snps"].tolist() == [2, 2]


@pytest.mark.parametrize(
    ("start", "step", "expected", "callable_cm"),
    [
        (100_000_001, 999, [], 0.000999),
        (100_000_001, 1000, [2], 0.001),
        (100_000_001, 1001, [], 0.0),
    ],
)
def test_small_inclusive_map_limits(start, step, expected, callable_cm):
    frame = pd.DataFrame(
        {"chrom": "1", "pos": [start, start + step], "genotype": "AA"},
        index=pd.Index(["rs1", "rs2"], name="rsid"),
    )
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.001,
        min_segment_snps=2,
        max_gap_cm=0.001,
    )
    assert result.one_chrom["snps"].tolist() == expected
    assert result.two_chrom["snps"].tolist() == expected
    assert result.callable_cm == pytest.approx(callable_cm)


@pytest.mark.parametrize(("sex", "expected"), [(Sex.MALE, 1.0), (Sex.FEMALE, 2.0)])
def test_x_counts_toward_total_but_not_callable_cm(sex, expected):
    frame = pd.DataFrame(
        {"chrom": "X", "pos": [3_000_000, 4_000_000], "genotype": "AA"},
        index=pd.Index(["rs1", "rs2"], name="rsid"),
    )
    genetic_map = GeneticMap.from_frames(
        "non-PAR",
        {"X": pd.DataFrame({"pos": frame["pos"], "rate": 1, "map": [0, 1]})},
    )
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (Sex.FEMALE, sex),
        genetic_map,
        min_subsegment_cm=1.0,
        min_segment_snps=2,
    )
    assert result.total_cm == expected
    assert result.callable_cm == 0.0


def _matching_frame(positions, chrom="1", genotype="AA"):
    return pd.DataFrame(
        {"chrom": chrom, "pos": positions, "genotype": genotype},
        index=pd.Index([f"rs{i}" for i in range(len(positions))], name="rsid"),
    )


@pytest.mark.parametrize(
    ("positions", "cm"),
    [
        ([1, 1_500_001], [0.4, 1.9]),
        ([1, 750_001, 1_500_001], [0.4, 1.15, 1.9]),
        ([1, 1_500_001], [-99.6, -98.1]),
    ],
)
def test_inclusive_length_is_stable_under_redundant_knots_and_translation(
    positions, cm
):
    frame = _matching_frame(np.linspace(1, 750_001, 1100, dtype=int))
    genetic_map = GeneticMap.from_frames(
        "synthetic",
        {"1": pd.DataFrame({"pos": positions, "rate": 1, "map": cm})},
    )
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        genetic_map,
        min_subsegment_cm=0.75,
        min_segment_snps=1100,
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert list(
            segments[["start", "end", "snps"]].itertuples(index=False, name=None)
        ) == [(1, 750_001, 1100)]
        assert segments["cMs"].item() == pytest.approx(0.75, abs=1e-9, rel=0)
    assert result.callable_cm == pytest.approx(0.75, abs=1e-9, rel=0)


@pytest.mark.parametrize(("end", "passes"), [(327_681, True), (327_682, False)])
def test_inclusive_genetic_gap_on_uniform_map(end, passes):
    frame = _matching_frame([1, end], "6")
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(rate=3.0517578125, chromosomes=["6"]),
        min_subsegment_cm=1.0,
        min_segment_snps=2,
    )
    for segments in (result.one_chrom, result.two_chrom):
        if passes:
            assert segments["snps"].tolist() == [2]
            assert segments["cMs"].item() == pytest.approx(1, abs=1e-9, rel=0)
        else:
            assert segments.empty
    assert result.callable_cm == pytest.approx(float(passes), abs=1e-9, rel=0)


@pytest.mark.parametrize(("span", "expected"), [(0.0, [2]), (1e-10, [])])
def test_zero_max_gap_is_exact(span, expected):
    frame = _matching_frame([1, 101])
    genetic_map = GeneticMap.from_frames(
        "synthetic",
        {"1": pd.DataFrame({"pos": [1, 101], "rate": 0, "map": [0.0, span]})},
    )
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        genetic_map,
        min_subsegment_cm=0.0,
        max_gap_cm=0.0,
        min_segment_snps=2,
    )
    assert result.one_chrom["snps"].tolist() == expected
    assert result.two_chrom["snps"].tolist() == expected
    assert result.callable_cm == 0.0


def test_allele_order_matches_and_invalid_alleles_supply_no_support():
    first = _matching_frame([1, 101, 201], genotype=["AG", "AG", "ID"])
    second = first.assign(genotype=["GA", "GA", "DI"])
    result = find_shared_dna(
        (first, second),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0,
        min_segment_snps=2,
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert list(
            segments[["start", "end", "snps"]].itertuples(index=False, name=None)
        ) == [(1, 101, 2)]
    assert result.callable_cm == pytest.approx(0.0001, abs=1e-9, rel=0)


@pytest.mark.parametrize("reverse", [False, True])
def test_callback_can_reorder_unnamed_loci(reverse):
    frame = _matching_frame([10, 20, 30])
    frame.index = pd.Index(["1:10", "1:20", "1:30"], name="rsid")
    genetic_map = GeneticMap.from_frames(
        "synthetic",
        {"1": pd.DataFrame({"pos": [10, 20, 30], "rate": 0, "map": [0, 0.4, 0.95]})},
    )

    def keep(common: pd.DataFrame) -> pd.Series[bool]:
        assert common.index.tolist() == ["1:10", "1:20", "1:30"]
        mask = common["pos"].ne(10)
        return mask.iloc[::-1] if reverse else mask

    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        genetic_map,
        min_subsegment_cm=0.5,
        min_segment_snps=2,
        filters=[keep],
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert segments[["start", "end", "snps"]].to_numpy().tolist() == [[20, 30, 2]]
        assert segments["cMs"].item() == pytest.approx(0.55, abs=1e-9, rel=0)
    assert result.callable_cm == pytest.approx(0.55, abs=1e-9, rel=0)


@pytest.mark.parametrize(
    ("option", "error"),
    [
        ("min_subsegment_cm", ValueError),
        ("min_segment_cm", ValueError),
        ("max_gap_cm", ValueError),
        ("min_segment_snps", TypeError),
        ("max_gap_bp", TypeError),
    ],
)
def test_duration_is_not_a_numeric_limit(option, error):
    frame = _matching_frame([10, 20])
    limits = {
        "min_subsegment_cm": 0.5,
        "min_segment_snps": 2,
        option: np.timedelta64(1, "ns"),
    }
    with pytest.raises(error, match=option):
        find_shared_dna(
            (frame, frame),
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["1"]),
            **limits,
        )


@pytest.mark.parametrize("option", ["min_segment_cm", "max_gap_cm"])
@pytest.mark.parametrize(
    "value", [-1, False, "1", np.nan, np.inf, -(10**400), 10**400, Fraction(1, 10**400)]
)
def test_invalid_cm_limit(
    frames: tuple[pd.DataFrame, pd.DataFrame], option: str, value: object
) -> None:
    with pytest.raises(ValueError, match=option):
        find_shared_dna(
            frames,
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["1"]),
            min_subsegment_cm=0.75,
            min_segment_snps=2,
            **{option: value},
        )


@pytest.mark.parametrize(
    ("span", "min_subsegment_cm", "min_segment_cm", "passes", "callable_span"),
    [
        (0.75 - 5e-10, 0.75, None, True, True),
        (1.0 + 5e-10, 0.75, None, True, True),
        (0.75 - 2e-9, 0.75, None, False, True),
        (1.0 + 2e-9, 0.75, None, False, False),
        (0.75 - 5e-10, 0.0, 0.75, True, True),
        (0.75 - 2e-9, 0.0, 0.75, False, True),
        (0.0, 0.0, 0.0, True, True),
        (0.0, 0.0, math.ulp(0.0), False, True),
        (0.0, 0.0, 1e-10, False, True),
        (1e-10, 0.0, 2e-10, True, True),
    ],
)
def test_cm_tolerance_preserves_unrounded_distances(
    span: float,
    min_subsegment_cm: float,
    min_segment_cm: float | None,
    passes: bool,
    callable_span: bool,
) -> None:
    frame = _matching_frame([10, 20])
    genetic_map = GeneticMap.from_frames(
        "synthetic",
        {"1": pd.DataFrame({"pos": [10, 20], "rate": 0, "map": [0, span]})},
    )
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        genetic_map,
        min_subsegment_cm=min_subsegment_cm,
        min_segment_snps=2,
        min_segment_cm=min_segment_cm,
    )
    expected = [span] if passes else []
    assert result.parameters["min_segment_cm"] == min_segment_cm
    assert result.one_chrom["cMs"].tolist() == expected
    assert result.two_chrom["cMs"].tolist() == expected
    assert result.callable_cm == (span if callable_span else 0)


@pytest.mark.parametrize(
    (
        "middle",
        "next_call",
        "minimum",
        "one_counts",
        "two_counts",
        "one_errors",
        "two_errors",
    ),
    [
        ("GG", "AA", 2000, [2000], [2000], True, True),
        ("AG", "AA", 2000, [2001], [2000], False, True),
        (None, "AA", 2000, [2000], [2000], False, False),
        ("GG", "GG", 1, [1000, 999], [1000, 999], False, False),
    ],
)
def test_isolated_contradictions_stitch_independently(
    middle, next_call, minimum, one_counts, two_counts, one_errors, two_errors
):
    first = _matching_frame(range(1, 2_000_002, 1000))
    second = first.rename(index={"rs1000": "alt1000"})
    second.loc[["alt1000", "rs1001"], "genotype"] = [middle, next_call]
    result = find_shared_dna(
        (first, second),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.75,
        min_segment_snps=minimum,
    )
    name = "alt1000;rs1000"
    for segments, rsids, counts, stitched in zip(
        (result.one_chrom, result.two_chrom),
        result._legacy_rsids(),
        (one_counts, two_counts),
        (one_errors, two_errors),
        strict=True,
    ):
        assert segments["snps"].tolist() == counts
        assert segments["cMs"].sum() == pytest.approx(2 if len(counts) == 1 else 1.997)
        assert rsids.tolist() == ([name] if stitched else [])
    assert result.discrepant_snps.to_dict("records") == (
        [{"chrom": "1", "pos": 1_000_001, "rsid": name}] if two_errors else []
    )
    assert result.callable_cm == pytest.approx(2.0)


@pytest.mark.parametrize("minimum", [12, 13])
def test_stitch_chain_reports_only_discrepancies_in_retained_runs(minimum):
    first = _matching_frame(range(1, 1_400_002, 100_000)).rename(
        index={"rs3": "same", "rs7": "same", "rs11": "1:1100001"}
    )
    second = first.copy()
    second.loc[["same", "1:1100001"], "genotype"] = "GG"
    result = find_shared_dna(
        (first, second),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0.2,
        min_segment_snps=minimum,
    )
    for segments, rsids in zip(
        (result.one_chrom, result.two_chrom), result._legacy_rsids(), strict=True
    ):
        assert segments["snps"].tolist() == ([12] if minimum == 12 else [])
        assert rsids.tolist() == (
            ["same", "same", "1:1100001"] if minimum == 12 else []
        )
    assert result.discrepant_snps.to_dict("records") == (
        [
            {"chrom": "1", "pos": 300_001, "rsid": "same"},
            {"chrom": "1", "pos": 700_001, "rsid": "same"},
            {"chrom": "1", "pos": 1_100_001, "rsid": None},
        ]
        if minimum == 12
        else []
    )
    assert result.callable_cm == pytest.approx(1.4)


@pytest.mark.parametrize(
    ("start", "end"),
    [(10.5, 10.5), (True, 10), (np.timedelta64(10, "ns"), 10), (0, 10), (11, 10)],
)
def test_direct_region_filter_rejects_invalid_endpoints(start, end):
    frame = _matching_frame([1, 10, 20])
    with pytest.raises(ValueError, match="Invalid region"):
        find_shared_dna(
            (frame, frame),
            ("C1", "C2"),
            (None, None),
            GeneticMap.uniform(chromosomes=["1"]),
            min_subsegment_cm=0,
            min_segment_snps=1,
            filters=[_ExcludeRegions((("1", start, end),))],
        )


def test_integer_point_exclusion_splits_runs():
    frame = _matching_frame([1, 10, 20])
    result = find_shared_dna(
        (frame, frame),
        ("C1", "C2"),
        (None, None),
        GeneticMap.uniform(chromosomes=["1"]),
        min_subsegment_cm=0,
        min_segment_snps=1,
        filters=[_ExcludeRegions((("1", np.int64(10), np.int64(10)),))],
    )
    for segments in (result.one_chrom, result.two_chrom):
        assert segments[["start", "end"]].values.tolist() == [[1, 1], [20, 20]]
