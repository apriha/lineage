"""Hand-calculated shared-DNA examples on synthetic GRCh37 loci."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd
import pytest

from lineage.maps import GeneticMap
from lineage.reconstruction.encoding import align, encode
from lineage.results import SharedDNA
from lineage.shared_dna import _ExcludeRegions, find_shared_dna
from lineage.types import Sex

_SEX = {"M1": Sex.FEMALE, "F1": Sex.MALE, "C1": Sex.FEMALE, "C2": Sex.MALE}
_Segment = tuple[str, int, int, float, int]


def _match(
    points: Mapping[int, float],
    *,
    min_subsegment_cm: float = 0.5,
    min_segment_snps: int = 2,
    min_segment_cm: float | None = None,
    max_gap_cm: float = 1.0,
    max_gap_bp: int = 1_000_000,
    excluded: tuple[int, int] | None = None,
    regions: tuple[str, ...] = ("1",),
    unknown_sex: str | None = None,
    rsids: Mapping[int, str] | None = None,
    **calls: Mapping[int, str | None],
) -> SharedDNA:
    """A missing key is unassayed. A key with value None is an assayed no-call."""
    # Use the supplied cumulative cM values even when rate is zero.
    table = pd.DataFrame(
        {"pos": list(points), "rate": 0.0, "map": list(points.values())}
    )
    genetic_map = GeneticMap.from_frames("synthetic", {r: table for r in regions})
    rsids = rsids or {}
    encoded = {}
    sexes = {}
    for person, genotypes in calls.items():
        sexes[person] = None if person == unknown_sex else _SEX[person]
        frame = pd.DataFrame(
            [
                (rsids.get(pos, f"{chrom}:{pos}"), chrom, pos, genotype)
                for chrom in regions
                for pos, genotype in genotypes.items()
            ],
            columns=["rsid", "chrom", "pos", "genotype"],
        ).set_index("rsid")
        encoded[person] = encode(frame, sex=sexes[person])[0]

    filters = () if excluded is None else (_ExcludeRegions((("1", *excluded),)),)
    return find_shared_dna(
        align(encoded, sexes=sexes),
        genetic_map,
        min_subsegment_cm=min_subsegment_cm,
        min_segment_snps=min_segment_snps,
        min_segment_cm=min_segment_cm,
        max_gap_cm=max_gap_cm,
        max_gap_bp=max_gap_bp,
        filters=filters,
    )


def _check(
    result: SharedDNA,
    *,
    callable_cm: float,
    total_cm: float | None,
    one: list[_Segment] | None = None,
    two: list[_Segment] | None = None,
    discrepancies: tuple[tuple[str, int, str | None], ...] = (),
    legacy: tuple[tuple[str, ...], tuple[str, ...]] | None = ((), ()),
) -> None:
    assert result.callable_cm == callable_cm
    if total_cm is not None:
        assert result.total_cm == total_cm
    for frame, expected in ((result.one_chrom, one), (result.two_chrom, two)):
        assert list(frame.columns) == ["chrom", "start", "end", "cMs", "snps"]
        assert list(frame.itertuples(index=False, name=None)) == (expected or [])
    frame = result.discrepant_snps
    assert list(frame.columns) == ["chrom", "pos", "rsid"]
    assert tuple(frame.itertuples(index=False, name=None)) == discrepancies
    if legacy is not None:
        first, second = result._legacy_rsids()
        assert isinstance(first, pd.Index) and isinstance(second, pd.Index)
        assert (tuple(first), tuple(second)) == legacy


def test_all_uncalled() -> None:
    # Three rows covering 1 cM supply zero supporting loci and zero intervals.
    missing = {100: None, 200: None, 300: None}
    result = _match({100: 0, 200: 0.5, 300: 1}, M1=missing, C1=missing)
    _check(result, callable_cm=0, total_cm=0)


def test_missing_and_unassayed_loci_inside_and_at_ends() -> None:
    # Only 200 and 500 support a run. Their distance is 1 - 0.25 = 0.75 cM.
    points = {100: 0, 200: 0.25, 300: 0.5, 400: 0.75, 500: 1, 600: 1.25}
    result = _match(
        points,
        M1=dict.fromkeys(points, "AA"),
        C1={100: None, 200: "AG", 300: None, 500: "AG"},
    )
    _check(result, callable_cm=0.75, total_cm=0.75, one=[("1", 200, 500, 0.75, 2)])


@pytest.mark.parametrize(
    ("min_subsegment_cm", "min_segment_snps", "passes"),
    [(1.0, 3, True), (1.25, 3, False), (1.0, 4, False)],
)
def test_thresholds_after_large_gap(
    min_subsegment_cm: float, min_segment_snps: int, passes: bool
) -> None:
    # The isolated first SNP contributes nothing. Three SNPs span 101 - 100 = 1 cM.
    points = {100: 0, 200: 100, 300: 100.5, 400: 101}
    result = _match(
        points,
        min_subsegment_cm=min_subsegment_cm,
        min_segment_snps=min_segment_snps,
        M1=dict.fromkeys(points, "AA"),
        C1=dict.fromkeys(points, "AG"),
    )
    one = [("1", 200, 400, 1.0, 3)] if passes else []
    _check(result, callable_cm=1, total_cm=1 if passes else 0, one=one)


def test_genetic_gap_limit() -> None:
    # Each 1 cM step counts. The no-call at 250 cannot bridge the 1.25 cM gap.
    points = {100: 0, 200: 1, 250: 1.5, 300: 2.25, 400: 3.25}
    result = _match(
        points,
        M1=dict.fromkeys(points, "AA"),
        C1={100: "AG", 200: "AG", 250: None, 300: "AG", 400: "AG"},
    )
    one = [("1", 100, 200, 1.0, 2), ("1", 300, 400, 1.0, 2)]
    _check(result, callable_cm=2, total_cm=2, one=one)


@pytest.mark.parametrize("clamped", [False, True])
def test_physical_gap_on_flat_or_clamped_map(clamped: bool) -> None:
    # Exactly 1 Mb spans 0.5 cM on the left. The next 1,000,001 bp span 0 cM
    # but must break the run. Only the unclamped right side gains another 0.5 cM.
    positions = (1, 1_000_001, 2_000_002, 3_000_002)
    points = {1: 0, 1_000_001: 0.5}
    one = [("1", 1, 1_000_001, 0.5, 2)]
    if not clamped:
        points.update({2_000_002: 0.5, 3_000_002: 1})
        one.append(("1", 2_000_002, 3_000_002, 0.5, 2))
    result = _match(
        points, M1=dict.fromkeys(positions, "AA"), C1=dict.fromkeys(positions, "AG")
    )
    cm = 0.5 if clamped else 1.0
    _check(result, callable_cm=cm, total_cm=cm, one=one)


def test_constant_map() -> None:
    # All three calls clamp to 7 cM. Their span is 7 - 7 = 0 cM.
    calls = {100: "AA", 200: "AA", 300: "AA"}
    result = _match({200: 7}, C1=calls, C2=calls)
    _check(result, callable_cm=0, total_cm=0)


def test_exclusion_between_markers() -> None:
    # The entire interval 200–300 is lost, leaving 0.5 cM on each side.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5}
    result = _match(
        points,
        excluded=(240, 260),
        M1=dict.fromkeys(points, "AA"),
        C1=dict.fromkeys(points, "AG"),
    )
    one = [("1", 100, 200, 0.5, 2), ("1", 300, 400, 0.5, 2)]
    _check(result, callable_cm=1, total_cm=1, one=one)


def test_called_contradiction() -> None:
    # Both 0.5 cM flanks qualify. The 1 cM bridge adds length but no support.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5, 500: 2}
    result = _match(
        points,
        C1=dict.fromkeys(points, "AA"),
        C2={100: "AA", 200: "AA", 300: "CC", 400: "AA", 500: "AA"},
    )
    both = [("1", 100, 500, 2.0, 4)]
    _check(
        result,
        callable_cm=2,
        total_cm=4,
        one=both,
        two=both,
        discrepancies=(("1", 300, None),),
        legacy=None,
    )


def test_only_second_copy_needs_stitching() -> None:
    # AA and AG share A at 300. The two-copy bridge is exactly 1 Mb and 1 cM.
    points = {100: 0, 200: 0.5, 300: 1, 1_000_200: 1.5, 1_000_300: 2}
    calls = dict.fromkeys(points, "AA")
    result = _match(points, rsids={300: "rs3"}, C1=calls, C2=calls | {300: "AG"})
    _check(
        result,
        callable_cm=2,
        total_cm=4,
        one=[("1", 100, 1_000_300, 2.0, 5)],
        two=[("1", 100, 1_000_300, 2.0, 4)],
        discrepancies=(("1", 300, "rs3"),),
        legacy=((), ("rs3",)),
    )


@pytest.mark.parametrize("min_segment_snps", [6, 7])
def test_stitch_chain_before_counting_support(min_segment_snps: int) -> None:
    # Three 0.5 cM runs plus two 1 cM bridges span 3.5 cM with 2 + 2 + 2 SNPs.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5, 500: 2, 600: 2.5, 700: 3, 800: 3.5}
    calls = dict.fromkeys(points, "AA")
    result = _match(
        points,
        min_segment_snps=min_segment_snps,
        rsids={300: "rs9", 600: "rs2"},
        C1=calls,
        C2=calls | {300: "CC", 600: "CC"},
    )
    if min_segment_snps == 7:
        _check(result, callable_cm=3.5, total_cm=0)
        return
    both = [("1", 100, 800, 3.5, 6)]
    _check(
        result,
        callable_cm=3.5,
        total_cm=7,
        one=both,
        two=both,
        discrepancies=(("1", 300, "rs9"), ("1", 600, "rs2")),
        legacy=(("rs9", "rs2"), ("rs9", "rs2")),
    )


def test_short_flank_cannot_be_rescued_by_stitching() -> None:
    # The right flank spans just 1.75 - 1.5 = 0.25 cM. Only the left survives.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5, 500: 1.75}
    calls = dict.fromkeys(points, "AA")
    result = _match(points, C1=calls, C2=calls | {300: "CC"})
    both = [("1", 100, 200, 0.5, 2)]
    _check(result, callable_cm=1.75, total_cm=1, one=both, two=both)


def test_two_consecutive_errors_prevent_stitching() -> None:
    # The outer supports at 200 and 500 are only 1 cM apart, but flank two errors.
    points = {100: 0, 200: 0.5, 300: 0.75, 400: 1.25, 500: 1.5, 600: 2}
    calls = dict.fromkeys(points, "AA")
    result = _match(points, C1=calls, C2=calls | {300: "CC", 400: "CC"})
    both = [("1", 100, 200, 0.5, 2), ("1", 500, 600, 0.5, 2)]
    _check(result, callable_cm=2, total_cm=2, one=both, two=both)


@pytest.mark.parametrize(
    ("right", "right_cm", "excluded", "callable_cm"),
    [
        (1_000_201, 1.5, None, 2),  # 1,000,001 bp between supports
        (1_000_200, 1.75, None, 2.25),  # 1.25 cM between supports
        (1_000_200, 1.5, (240, 260), 1.5),  # lose the 0.5 cM before the error
    ],
)
def test_stitch_cannot_cross_gap_or_exclusion(
    right: int, right_cm: float, excluded: tuple[int, int] | None, callable_cm: float
) -> None:
    # Each step to the error is within both limits. Stitching must check the
    # entire interval from 200 to right, leaving separate 0.5 cM runs.
    end = right + 100
    points = {100: 0, 200: 0.5, 500_200: 1, right: right_cm, end: right_cm + 0.5}
    calls = dict.fromkeys(points, "AA")
    result = _match(points, excluded=excluded, C1=calls, C2=calls | {500_200: "CC"})
    both = [("1", 100, 200, 0.5, 2), ("1", right, end, 0.5, 2)]
    _check(result, callable_cm=callable_cm, total_cm=2, one=both, two=both)


def test_unrelated_pair_without_matches() -> None:
    # AA and CC never match. Each of the two intervals adds 0.5 callable cM.
    points = {100: 0, 200: 0.5, 300: 1}
    result = _match(
        points, M1=dict.fromkeys(points, "AA"), F1=dict.fromkeys(points, "CC")
    )
    _check(result, callable_cm=1, total_cm=0)


def test_disjoint_chips() -> None:
    # The assays overlap in range, but the two chips have no locus in common.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5}
    result = _match(points, M1={100: "AA", 300: "AA"}, C1={200: "AA", 400: "AA"})
    _check(result, callable_cm=0, total_cm=0)


def test_homozygous_family() -> None:
    # All four people have two matching copies over 1 cM, worth 2 copy-weighted cM.
    calls = {100: "AA", 200: "AA", 300: "AA"}
    result = _match({100: 0, 200: 0.5, 300: 1}, M1=calls, F1=calls, C1=calls, C2=calls)
    both = [("1", 100, 300, 1.0, 3)]
    _check(result, callable_cm=1, total_cm=2, one=both, two=both)


def test_nested_two_copy_run() -> None:
    # One copy matches throughout. A second matches only from 200 to 300.
    points = {100: 0, 200: 0.5, 300: 1, 400: 1.5}
    result = _match(
        points,
        M1=dict.fromkeys(points, "AA"),
        C1={100: "AG", 200: "AA", 300: "AA", 400: "AG"},
    )
    _check(
        result,
        callable_cm=1.5,
        total_cm=2,
        one=[("1", 100, 400, 1.5, 4)],
        two=[("1", 200, 300, 0.5, 2)],
    )


def test_pairwise_compatibility_without_a_common_allele() -> None:
    # M1/F1 share A, M1/C1 share G and F1/C1 share C at all three loci.
    points = {100: 0, 200: 0.5, 300: 1}
    result = _match(
        points,
        M1=dict.fromkeys(points, "AG"),
        F1=dict.fromkeys(points, "AC"),
        C1=dict.fromkeys(points, "CG"),
    )
    _check(result, callable_cm=1, total_cm=1, one=[("1", 100, 300, 1.0, 3)])


def test_mixed_ploidy_x() -> None:
    # Both spellings of C2's single X allele match M1 over 1 cM. No autosomes.
    result = _match(
        {3_000_000: 0, 4_000_000: 1},
        regions=("X",),
        M1={3_000_000: "AA", 4_000_000: "AA"},
        C2={3_000_000: "A", 4_000_000: "AA"},
    )
    _check(
        result,
        callable_cm=0,
        total_cm=None,
        one=[("X", 3_000_000, 4_000_000, 1.0, 2)],
    )


def test_unknown_sex_excludes_only_x() -> None:
    # Identical calls on both chromosomes leave only chromosome 1's two copies.
    calls = {3_000_000: "AA", 4_000_000: "AA"}
    result = _match(
        {3_000_000: 0, 4_000_000: 1},
        regions=("1", "X"),
        unknown_sex="C1",
        M1=calls,
        C1=calls,
    )
    both = [("1", 3_000_000, 4_000_000, 1.0, 2)]
    _check(result, callable_cm=1, total_cm=2, one=both, two=both)


def test_x_cannot_cross_second_pseudoautosomal_region() -> None:
    # The last step is only 329,518 bp and clamps to 0 cM, but crosses PAR2.
    # Only the first two loci belong to the 0.5 cM run.
    calls = {154_431_043: "AA", 154_931_043: "AA", 155_260_561: "AA"}
    result = _match(
        {154_431_043: 0, 154_931_043: 0.5},
        regions=("X",),
        M1=calls,
        C1=calls,
    )
    both = [("X", 154_431_043, 154_931_043, 0.5, 2)]
    _check(result, callable_cm=0, total_cm=None, one=both, two=both)


@pytest.mark.parametrize("minimum", [1.5, 1.500000002])
def test_minimum_after_stitching(minimum: float) -> None:
    points = {10: 0.0, 20: 0.5, 30: 0.75, 40: 1.0, 50: 1.5}
    calls = dict.fromkeys(points, "AA")
    result = _match(
        points,
        min_segment_snps=4,
        min_segment_cm=minimum,
        rsids={30: "rs1"},
        C1=calls,
        C2={**calls, 30: "CC"},
    )

    # Two 0.5 cM runs plus the 0.5 cM bridge give 1.5 cM on four supports.
    if minimum == 1.5:
        segment = [("1", 10, 50, 1.5, 4)]
        _check(
            result,
            callable_cm=1.5,
            total_cm=3.0,
            one=segment,
            two=segment,
            discrepancies=(("1", 30, "rs1"),),
            legacy=(("rs1",), ("rs1",)),
        )
    else:
        _check(result, callable_cm=1.5, total_cm=0.0)


@pytest.mark.parametrize("minimum", [None, 3.0])
def test_minimum_on_nested_matches(minimum: float | None) -> None:
    points = {
        10: 0.0,
        20: 0.5,
        30: 1.0,
        40: 1.25,
        50: 1.5,
        60: 2.0,
        70: 2.25,
        80: 2.5,
        90: 3.0,
    }
    calls = dict.fromkeys(points, "AA")
    result = _match(
        points,
        min_segment_snps=6,
        min_segment_cm=minimum,
        rsids={40: "rs1", 70: "rs2"},
        C1=calls,
        C2={**calls, 10: "AC", 40: "CC", 70: "AC"},
    )

    # AC supports one allele at 10 and 70. Identity starts 0.5 cM later
    # and joins three 0.5 cM runs across two 0.5 cM gaps.
    one = [("1", 10, 90, 3.0, 8)]
    if minimum is None:
        _check(
            result,
            callable_cm=3.0,
            total_cm=5.5,
            one=one,
            two=[("1", 20, 90, 2.5, 6)],
            discrepancies=(("1", 40, "rs1"), ("1", 70, "rs2")),
            legacy=(("rs1",), ("rs1", "rs2")),
        )
    else:
        _check(
            result,
            callable_cm=3.0,
            total_cm=3.0,
            one=one,
            discrepancies=(("1", 40, "rs1"),),
            legacy=(("rs1",), ()),
        )


@pytest.mark.parametrize(
    ("midpoint", "max_gap_cm", "max_gap_bp", "callable_cm", "joined"),
    [
        (None, 1.0, 20, 2.0, True),
        ("CC", 1.0, 20, 2.0, True),
        (None, 0.5, 20, 1.0, False),
        ("CC", 0.5, 20, 2.0, False),
        (None, 1.0, 19, 1.0, False),
        ("CC", 1.0, 19, 2.0, False),
    ],
)
def test_gap_across_midpoint(
    midpoint: str | None,
    max_gap_cm: float,
    max_gap_bp: int,
    callable_cm: float,
    joined: bool,
) -> None:
    points = {10: 0.0, 20: 0.5, 30: 1.0, 40: 1.5, 50: 2.0}
    calls = dict.fromkeys(points, "AA")
    result = _match(
        points,
        max_gap_cm=max_gap_cm,
        max_gap_bp=max_gap_bp,
        rsids={30: "rs1"},
        C1=calls,
        C2={**calls, 30: midpoint},
    )

    # Supports 20 and 40 are 1 cM and 20 bp apart. A called midpoint
    # halves both distances for callability alone, preserving all 2 cM.
    segments = (
        [("1", 10, 50, 2.0, 4)]
        if joined
        else [("1", 10, 20, 0.5, 2), ("1", 40, 50, 0.5, 2)]
    )
    bridged = joined and midpoint == "CC"
    _check(
        result,
        callable_cm=callable_cm,
        total_cm=4.0 if joined else 2.0,
        one=segments,
        two=segments,
        discrepancies=(("1", 30, "rs1"),) if bridged else (),
        legacy=(("rs1",), ("rs1",)) if bridged else ((), ()),
    )
