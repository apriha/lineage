"""Validation, resource limits and reporting for autosomal linked inference."""

from __future__ import annotations

import tracemalloc
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import replace
from fractions import Fraction

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from lineage.reconstruction.constraints import project_forced
from lineage.reconstruction.encoding import (
    _CARRIES,
    _TWO_ANY,
    _Calls,
    _DerivedCalls,
    _pair,
)
from lineage.reconstruction.inference import (
    CoupleFact,
    InferenceResourceLimit,
    PosteriorBlock,
    infer_unit,
    project_calls,
)
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.units import plan_units
from lineage.types import Loci
from tests.support.arrays import assert_read_only
from tests.support.pedigrees import nuclear

_BUDGET = 512 * 1024**2
_AA = _pair(0, 0)
_AG = _pair(0, 2) | _pair(2, 0)
_AC = _pair(0, 1) | _pair(1, 0)
_A = _CARRIES[0] & _TWO_ANY
_G = _CARRIES[2] & _TWO_ANY


@contextmanager
def _allocation_size() -> Iterator[Callable[[], int]]:
    """Measure an incremental peak or retained bytes under another trace."""
    owns_trace = not tracemalloc.is_tracing()
    if owns_trace:
        tracemalloc.start()
    try:
        before, _ = tracemalloc.get_traced_memory()

        def measure() -> int:
            retained, peak = tracemalloc.get_traced_memory()
            return (peak if owns_trace else retained) - before

        yield measure
    finally:
        if owns_trace:
            tracemalloc.stop()


def _calls(loci: Loci, masks: Sequence[int], *, cls: type[_Calls] = _Calls) -> _Calls:
    return cls(
        loci,
        masks,
        [-1] * len(masks),
        [[int(mask != _TWO_ANY), 0, 0] for mask in masks],
    )


def test_empty_axis_and_all_uncalled() -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    assert (
        list(
            infer_unit(unit, pedigree, {}, np.empty(0), call_error=0, max_bytes=_BUDGET)
        )
        == []
    )
    loci = Loci("1", [10, 20, 30])
    evidence = {"C1": _calls(loci, [_TWO_ANY] * 3)}
    for block in infer_unit(
        unit, pedigree, evidence, np.zeros(3), call_error=0, max_bytes=_BUDGET
    ):
        assert not block.modeled.any()
        assert np.isnan(block.genotype).all()
        calls = project_calls(block, evidence, call_threshold=1)
        assert (calls.allowed == _TWO_ANY).all()
        assert not calls.kinds.any()
        assert not calls.likely_error.any()


@pytest.mark.parametrize(
    ("cm", "error"),
    [
        (np.array([0, 1]), TypeError),
        (np.array([[0.0, 1.0]]), ValueError),
        (np.array([0.0, np.inf]), ValueError),
        (np.array([0.0, np.nan]), ValueError),
        (np.array([1.0, 0.0]), ValueError),
        (np.array([0.0, 1.0, 1.0]), ValueError),
    ],
)
def test_invalid_map(cm: np.ndarray, error: type[Exception]) -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    calls = {"M1": _calls(Loci("1", [1, 2]), [_AA, _AA])}
    with pytest.raises(error, match="cm"):
        list(infer_unit(unit, pedigree, calls, cm, call_error=0, max_bytes=_BUDGET))


@pytest.mark.parametrize(
    ("value", "error"),
    [
        (np.nan, ValueError),
        (-0.1, ValueError),
        (0.5, ValueError),
        (True, TypeError),
        (np.timedelta64(0, "ns"), TypeError),
        (10**400, ValueError),
        (Fraction(1, 2) - Fraction(1, 2**100), ValueError),
        (np.nextafter(np.longdouble(0), np.longdouble(-1)), ValueError),
        pytest.param(
            np.nextafter(np.longdouble(0), np.longdouble(1)),
            ValueError,
            marks=pytest.mark.skipif(
                np.finfo(np.longdouble).tiny == np.finfo(np.float64).tiny,
                reason="longdouble has the same range as float64",
            ),
        ),
    ],
)
def test_invalid_error(value: float, error: type[Exception]) -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    with pytest.raises(error, match="call_error"):
        list(
            infer_unit(
                unit, pedigree, {}, np.empty(0), call_error=value, max_bytes=_BUDGET
            )
        )


@pytest.mark.parametrize(
    "queries",
    [
        {("M1", "M1"): []},
        {("M1", "Nobody"): []},
        {("M1", "F1"): [(True, 1)]},
        {("M1", "F1"): [(0, "G")]},
        {("M1", "F1"): [(0,)]},
        {("M1", "F1"): [(np.timedelta64(1, "ns"), 1)]},
    ],
)
def test_invalid_couples(queries) -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    with pytest.raises(ValueError, match="couple"):
        list(
            infer_unit(
                unit,
                pedigree,
                {},
                np.zeros(1),
                call_error=0,
                max_bytes=_BUDGET,
                couples=queries,
            )
        )


@pytest.mark.parametrize(
    ("case", "error"),
    [
        ("outside", ValueError),
        ("axis", ValueError),
        ("derived", TypeError),
        ("inferred", ValueError),
        ("X", ValueError),
    ],
)
def test_invalid_evidence(case: str, error: type[Exception]) -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = Loci("X" if case == "X" else "1", [10_000_000])
    observation = _calls(
        loci, [_AA], cls=_DerivedCalls if case == "derived" else _Calls
    )
    evidence = {"F1" if case == "outside" else "M1": observation}
    if case == "axis":
        evidence["C1"] = _calls(Loci("1", [10_000_000]), [_AA])
    if case == "inferred":
        evidence["M1"] = _Calls(loci, [_AA], [-1], [[3, 0, 0]])
    with pytest.raises(error):
        list(
            infer_unit(
                unit, pedigree, evidence, np.zeros(1), call_error=0, max_bytes=_BUDGET
            )
        )


def test_budget_rejects_oversized_allocations_before_building_states(
    monkeypatch,
) -> None:
    def unexpected(*args, **kwargs):
        pytest.fail("oversized inputs reached inheritance-state construction")

    monkeypatch.setattr("lineage.reconstruction.inference._inheritance", unexpected)
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    evidence = {"M1": _calls(Loci("1", [10]), [_AA])}
    for budget, couples in [(1, None), (64 * 1024, {("M1", "F1"): [(0, 0)] * 1024})]:
        with pytest.raises(InferenceResourceLimit):
            list(
                infer_unit(
                    unit,
                    pedigree,
                    evidence,
                    np.zeros(1),
                    call_error=0,
                    max_bytes=budget,
                    couples=couples,
                )
            )
    with pytest.raises(TypeError, match="max_bytes"):
        list(
            infer_unit(
                unit, pedigree, evidence, np.zeros(1), call_error=0, max_bytes=True
            )
        )

    parents = [Person("M1", "Female"), Person("F1", "Male")]
    children = [Person(f"C{i}", "Female", "M1", "F1") for i in range(1, 80)]
    large = Pedigree([*parents, *children])
    (oversized,) = plan_units(large, large.names, max_states=1).units
    with pytest.raises(InferenceResourceLimit):
        list(
            infer_unit(
                oversized, large, evidence, np.zeros(1), call_error=0, max_bytes=_BUDGET
            )
        )


def test_projected_calls_keep_skipped_observations_and_owned_arrays() -> None:
    pedigree, tested = nuclear(2)
    (unit,) = plan_units(pedigree, tested, max_states=4).units
    loci = Loci("1", [10, 20])
    evidence = {
        "M1": _calls(loci, [_AA, _AA]),
        "C1": _calls(loci, [_AG, _AG]),
        "C2": _calls(loci, [_TWO_ANY, _AC]),
    }
    original = {name: block.allowed.copy() for name, block in evidence.items()}
    couple = ("F1", "M1")
    blocks = infer_unit(
        unit,
        pedigree,
        evidence,
        np.zeros(2),
        call_error=0,
        max_bytes=_BUDGET,
        couples={couple: [(None, None)]},
    )
    for block in blocks:
        projected = project_calls(block, evidence, call_threshold=1)
        father = block.people.index("F1")
        if block.start == 0:
            assert_array_equal(block.classes, [[0, 2]])
            assert_array_equal(projected.allowed[father], [_G])
            assert_array_equal(projected.kinds[father], [3])
            assert_array_equal(block.couples[couple].supported, [[1.0]])
        else:
            assert_array_equal(block.classes, [[-2, -2]])
            assert_array_equal(projected.allowed[father], [_TWO_ANY])
            assert np.isnan(block.couples[couple].supported).all()
        for name, initial in original.items():
            if initial[block.start] == _TWO_ANY and block.modeled[0]:
                continue
            row = block.people.index(name)
            assert_array_equal(
                projected.allowed[row], initial[block.start : block.start + 1]
            )
            assert_array_equal(evidence[name].allowed, initial)
        with pytest.raises(TypeError):
            block.couples[couple] = block.couples[couple]
        for array in (
            block.classes,
            block.genotype,
            block.modeled,
            block.supported_genotype,
            block.supported_allele,
            block.couples[couple].dosage,
            block.couples[couple].supported,
            projected.allowed,
            projected.kinds,
            projected.likely_error,
        ):
            assert_read_only(array)
        for threshold in (0.5, 1.01, np.inf):
            with pytest.raises(ValueError, match="call_threshold"):
                project_calls(block, evidence, call_threshold=threshold)


def test_cut_founder_uses_only_local_observations() -> None:
    pedigree = Pedigree(
        [
            Person("G1", "Female"),
            Person("G2", "Male"),
            Person("F1", "Male"),
            Person("M1", "Female", "G1", "G2"),
            Person("C1", "Female", "M1", "F1"),
        ]
    )
    loci = Loci("1", [10])
    evidence = {
        name: _calls(loci, [mask])
        for name, mask in (
            ("G1", _AA),
            ("G2", _AA),
            ("M1", _TWO_ANY),
            ("C1", _AG),
            ("F1", _AA),
        )
    }
    plan = plan_units(pedigree, evidence, max_states=16, cut_at=("M1",))
    for unit in plan.units:
        local = {name: evidence[name] for name in unit.tested}
        (block,) = infer_unit(
            unit, pedigree, local, np.zeros(1), call_error=0, max_bytes=_BUDGET
        )
        mother = block.people.index("M1")
        estimate = project_calls(block, local, call_threshold=1)
        expected = _AA if ("upper", "M1") in unit.people else _G
        assert_array_equal(estimate.allowed[mother], [expected])


def test_opposing_observations_at_same_map_position_stay_finite() -> None:
    pedigree, tested = nuclear(2)
    (unit,) = plan_units(pedigree, tested, max_states=4).units
    half = 1200
    cm = np.zeros(2 * half)
    loci = Loci("1", np.arange(1, len(cm) + 1))
    shared = {"M1": _calls(loci, [_AA] * len(cm)), "C1": _calls(loci, [_AA] * len(cm))}
    posteriors = []
    for calls in ([_AA] * half + [_AG] * half, [_AG] * half + [_AA] * half):
        result = np.empty((len(unit.people), len(cm), 3))
        evidence = {**shared, "C2": _calls(loci, calls)}
        for block in infer_unit(
            unit, pedigree, evidence, cm, call_error=0.001, max_bytes=_BUDGET
        ):
            result[:, block.start : block.start + len(block.modeled)] = block.genotype
        assert np.isfinite(result).all()
        np.testing.assert_allclose(result.sum(axis=-1), 1.0, atol=1e-12)
        posteriors.append(result)
    # Uniform starting states and a constant map make locus reversal symmetric.
    np.testing.assert_allclose(posteriors[0], posteriors[1][:, ::-1], atol=1e-12)


def test_tiny_positive_error_can_explain_two_conflicting_calls() -> None:
    pedigree, _ = nuclear(2)
    (unit,) = plan_units(pedigree, pedigree.names, max_states=4).units
    loci = Loci("1", [10])
    evidence = {
        "M1": _calls(loci, [_AA]),
        "F1": _calls(loci, [_AA]),
        "C1": _calls(loci, [_pair(2, 2)]),
        "C2": _calls(loci, [_pair(2, 2)]),
    }
    (block,) = infer_unit(
        unit, pedigree, evidence, np.zeros(1), call_error=1e-180, max_bytes=_BUDGET
    )
    for name in ("M1", "F1"):
        row = block.people.index(name)
        np.testing.assert_allclose(
            block.genotype[row, 0], np.array([4, 3, 6]) / 13, atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(
            block.supported_genotype[row, 0],
            np.array([4, 0, 3]) / 13,
            atol=1e-11,
            rtol=0,
        )
    for name in ("C1", "C2"):
        row = block.people.index(name)
        expected = np.array([4, 0, 9]) / 13
        np.testing.assert_allclose(block.genotype[row, 0], expected, atol=1e-11, rtol=0)
        np.testing.assert_allclose(
            block.supported_genotype[row, 0], expected, atol=1e-11, rtol=0
        )


def test_query_container_cost_is_reserved_for_an_uncalled_unit() -> None:
    pedigree = Pedigree(
        [
            Person("M1", "Female"),
            Person("F1", "Male"),
            *(Person(f"C{i}", "Female", "M1", "F1") for i in range(1, 101)),
        ]
    )
    (unit,) = plan_units(pedigree, pedigree.names, max_states=1).units
    requests = {
        (first, second): ()
        for first in pedigree.names
        for second in pedigree.names
        if first != second
    }
    with pytest.raises(InferenceResourceLimit):
        next(
            infer_unit(
                unit,
                pedigree,
                {},
                np.zeros(1),
                call_error=0,
                max_bytes=8_000_000,
                couples=requests,
            )
        )


def test_allele_support_tie_abstains_despite_roundoff() -> None:
    pedigree, _ = nuclear(2)
    (unit,) = plan_units(pedigree, pedigree.names, max_states=4).units
    loci = Loci("1", [10])
    evidence = {name: _calls(loci, [_AG]) for name in ("M1", "F1", "C2")}
    (block,) = infer_unit(
        unit, pedigree, evidence, np.zeros(1), call_error=0.001, max_bytes=_BUDGET
    )
    child = block.people.index("C1")
    assert (block.supported_allele[child, 0] > 0.6).all()
    calls = project_calls(block, evidence, call_threshold=0.6)
    assert_array_equal(calls.allowed[child], [_TWO_ANY])


@pytest.mark.parametrize("swap", [False, True])
def test_allele_support_tie_abstains_across_linked_sibship(swap: bool) -> None:
    pedigree, _ = nuclear(4)
    tested = ("C1", "C2", "C3", "C4")
    (unit,) = plan_units(pedigree, tested, max_states=64).units
    cm = np.arange(1000.0)
    loci = Loci("1", np.arange(1, len(cm) + 1))
    aa, gg = _AA, _pair(2, 2)
    evidence = {
        name: _calls(loci, [mask] * len(cm))
        for name, mask in zip(
            tested, (gg, aa, _AG, _AG) if swap else (aa, gg, _AG, _AG), strict=True
        )
    }
    for block in infer_unit(
        unit, pedigree, evidence, cm, call_error=0.025, max_bytes=_BUDGET
    ):
        father = block.people.index("F1")
        assert (block.supported_allele[father] >= 0.99).all()
        assert (np.abs(np.diff(block.supported_allele[father], axis=1)) <= 1e-11).all()
        calls = project_calls(block, evidence, call_threshold=0.99)
        assert (calls.allowed[father] == _TWO_ANY).all()


def test_certainty_threshold_preserves_a_supported_paternal_allele() -> None:
    pedigree, tested = nuclear(4)
    (unit,) = plan_units(pedigree, tested, max_states=64).units
    cm = np.arange(10.0)
    loci = Loci("1", np.arange(1, len(cm) + 1))
    evidence = {
        name: _calls(loci, [_AA if name == "M1" else _AG] * len(cm)) for name in tested
    }
    for block in infer_unit(
        unit, pedigree, evidence, cm, call_error=0, max_bytes=_BUDGET
    ):
        father = block.people.index("F1")
        assert (block.supported_allele[father, :, 1] == 1).all()
        calls = project_calls(block, evidence, call_threshold=1)
        assert_array_equal(calls.allowed[father], [_G] * len(block.modeled))


def test_projection_rejects_derived_blocks_and_inferred_kinds_in_its_span() -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = Loci("1", [10, 20])
    evidence = {"C1": _calls(loci, [_AG, _AG])}
    first, second = sorted(
        infer_unit(
            unit, pedigree, evidence, np.zeros(2), call_error=0, max_bytes=_BUDGET
        ),
        key=lambda block: block.start,
    )
    derived = _calls(loci, [_AG, _AG], cls=_DerivedCalls)
    inferred = _Calls(loci, [_AG, _AG], [-1, -1], [[1, 0, 0], [3, 0, 0]])
    with pytest.raises(TypeError, match="derived"):
        project_calls(first, {"C1": derived}, call_threshold=0.95)
    with pytest.raises(ValueError, match="inferred"):
        project_calls(second, {"C1": inferred}, call_threshold=0.95)
    assert (
        project_calls(first, {"C1": inferred}, call_threshold=0.95).kinds[
            first.people.index("C1"), 0
        ]
        == 1
    )


def test_underflowing_rate_retains_a_required_recombination() -> None:
    pedigree, _ = nuclear(2)
    (unit,) = plan_units(pedigree, pedigree.names, max_states=4).units
    loci = Loci("1", [10, 20])
    evidence = {
        "M1": _calls(loci, [_AG, _AG]),
        "F1": _calls(loci, [_AA, _AA]),
        "C1": _calls(loci, [_AA, _AA]),
        "C2": _calls(loci, [_AG, _AA]),
    }
    blocks = infer_unit(
        unit,
        pedigree,
        evidence,
        np.array([0.0, 1e-322]),
        call_error=0,
        max_bytes=_BUDGET,
    )
    for block in blocks:
        child = block.people.index("C2")
        assert block.genotype[child, 0, 1 if block.start == 0 else 0] == 1


def test_unrepresentable_fact_count_has_a_resource_outcome() -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    with pytest.raises(InferenceResourceLimit):
        next(
            infer_unit(
                unit,
                pedigree,
                {},
                np.zeros(1),
                call_error=0,
                max_bytes=_BUDGET,
                couples={("M1", "F1"): range(10**30)},
            )
        )


def test_generated_query_facts_fit_as_shared_values() -> None:
    class GeneratedFacts(Sequence[CoupleFact]):
        def __len__(self) -> int:
            return 100_000

        def __getitem__(self, index: int) -> CoupleFact:
            if index >= len(self):
                raise IndexError(index)
            return (index % 3, None)

    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    pair = ("M1", "F1")
    requests = {pair: GeneratedFacts()}
    cm = np.zeros(1)
    budget = 4_200_000
    blocks = infer_unit(
        unit, pedigree, {}, cm, call_error=0, max_bytes=budget, couples=requests
    )
    with _allocation_size() as allocated:
        block = next(blocks)
        # Keep the iterator alive to include the retained query snapshot.
        assert allocated() <= budget
    assert block.couples[pair].supported.shape == (1, len(requests[pair]))


@pytest.mark.parametrize(
    ("support", "expected"), [(np.nextafter(0.875, 0), _TWO_ANY), (0.875, _AA)]
)
def test_projection_applies_exact_support_threshold(
    support: float, expected: int
) -> None:
    block = PosteriorBlock(
        0,
        ("C1",),
        np.array([[0, 2]], dtype=np.int8),
        np.array([[[1.0, 0.0, 0.0]]]),
        np.ones(1, dtype=np.bool_),
        np.array([[[support, 0.0, 0.0]]]),
        np.zeros((1, 1, 2)),
        {},
    )
    assert_array_equal(
        project_calls(block, {}, call_threshold=0.875).allowed, [[expected]]
    )


@pytest.mark.parametrize(
    ("alleles", "expected"),
    [
        ((0.875 + 2e-11, 0.875), _A),
        ((0.875, 0.875 + 2e-11), _G),
        ((0.875, 0.875 + 5e-12), _TWO_ANY),
        ((np.nextafter(0.875, 0), 0.875 - 2e-11), _TWO_ANY),
    ],
)
def test_single_allele_requires_distinct_support_at_threshold(
    alleles: tuple[float, float], expected: int
) -> None:
    block = PosteriorBlock(
        0,
        ("C1",),
        np.array([[0, 2]], dtype=np.int8),
        np.array([[[0.0, 1.0, 0.0]]]),
        np.ones(1, dtype=np.bool_),
        np.array([[[0.0, 0.8, 0.0]]]),
        np.array([[alleles]]),
        {},
    )
    calls = project_calls(block, {}, call_threshold=0.875)
    assert_array_equal(calls.allowed, [[expected]])


def test_projection_rejects_short_mismatched_and_x_axes() -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = Loci("1", [10, 20, 30, 40])
    evidence = {"C1": _calls(loci, [_AA, _AA, _AG, _AG])}
    blocks = infer_unit(
        unit, pedigree, evidence, np.zeros(4), call_error=0, max_bytes=_BUDGET
    )
    block = next(block for block in blocks if block.start == 2)
    separate = _calls(Loci("1", [10, 20, 30, 40]), [_AA] * 4)
    with pytest.raises(ValueError, match="Loci axis"):
        project_calls(block, {"C1": separate}, call_threshold=0.875)

    # A directly constructed block has no retained source axis.
    detached = replace(block)
    short = _calls(Loci("1", [10, 20, 30]), [_AA, _AA, _AG])
    x_axis = _calls(
        Loci("X", [10_000_000, 20_000_000, 30_000_000, 40_000_000]), [_AA] * 4
    )
    for supplied in (short, x_axis):
        with pytest.raises(ValueError, match="autosomal block"):
            project_calls(detached, {"C1": supplied}, call_threshold=0.875)


def test_projection_requires_original_evidence_names_and_genotypes() -> None:
    pedigree, _ = nuclear(2)
    (unit,) = plan_units(pedigree, pedigree.names, max_states=4).units
    loci = Loci("1", [10, 20])
    evidence = {
        name: _calls(loci, [mask, mask])
        for name, mask in (("M1", _AA), ("F1", _pair(2, 2)), ("C1", _AG), ("C2", _AA))
    }
    original = evidence.copy()
    blocks = infer_unit(
        unit, pedigree, evidence, np.zeros(2), call_error=0.001, max_bytes=_BUDGET
    )
    block = next(block for block in blocks if block.start == 1)
    child = block.people.index("C2")
    result = project_calls(block, original, call_threshold=0.95)
    assert (result.allowed[child, 0], result.kinds[child, 0]) == (_AA, 1)

    del evidence["C2"]
    with pytest.raises(ValueError, match="original evidence names"):
        project_calls(block, evidence, call_threshold=0.95)
    evidence["C2"] = _calls(loci, [_AA, _AG])
    with pytest.raises(ValueError, match="differs from the original"):
        project_calls(block, evidence, call_threshold=0.95)

    evidence = dict(reversed(original.items()))
    evidence["C1"] = _Calls(loci, [_AA, _pair(2, 0)], [-1, 7], [[3, 0, 0], [1, 4, 0]])
    equivalent = project_calls(block, evidence, call_threshold=0.95)
    assert_array_equal(equivalent.allowed, result.allowed)
    assert_array_equal(equivalent.kinds, result.kinds)
    assert_array_equal(equivalent.likely_error, result.likely_error)


@pytest.mark.parametrize("supplied", [False, True])
def test_projection_accepts_only_supplied_names_for_uncalled_blocks(
    supplied: bool,
) -> None:
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = Loci("1", [10])
    uncalled = _calls(loci, [_TWO_ANY])
    evidence = {"C1": uncalled} if supplied else {}
    (block,) = infer_unit(
        unit, pedigree, evidence, np.zeros(1), call_error=0, max_bytes=_BUDGET
    )
    assert (
        project_calls(block, evidence, call_threshold=0.95).allowed == _TWO_ANY
    ).all()
    with pytest.raises(ValueError, match="original evidence names"):
        project_calls(block, {**evidence, "M1": uncalled}, call_threshold=0.95)
    with pytest.raises(ValueError, match="outside the block"):
        project_calls(replace(block), {"Nobody": uncalled}, call_threshold=0.95)


def test_observed_unit_fits_with_forced_result_and_couple_projection() -> None:
    pedigree, tested = nuclear(3)
    (unit,) = plan_units(pedigree, tested, max_states=16).units
    cm = np.arange(256.0)
    loci = Loci("1", np.arange(1, len(cm) + 1))
    evidence = {name: _calls(loci, [_AA, _AG] * (len(cm) // 2)) for name in tested}
    pair = ("M1", "F1")
    budget = 2 * 1024**2

    with _allocation_size() as allocated:
        forced = project_forced(unit, evidence, loci, max_bytes=budget)
        blocks = infer_unit(
            unit,
            pedigree,
            evidence,
            cm,
            call_error=0.001,
            max_bytes=budget,
            couples={pair: [(0, 2), ("has0", "has1")]},
        )
        consumed = 0
        for block in blocks:
            calls = project_calls(block, evidence, call_threshold=0.95)
            assert forced.allowed.shape == (len(unit.people), len(cm))
            assert calls.allowed.shape == (len(block.people), len(block.modeled))
            assert block.couples[pair].supported.shape == (len(block.modeled), 2)
            assert block.modeled.all()
            assert allocated() <= budget
            consumed += len(block.modeled)
    assert consumed == len(cm)


def test_direct_projection_checks_offsets_and_modeled_allele_classes() -> None:
    block = PosteriorBlock(
        1,
        ("C1",),
        np.array([[1, 2], [-2, -2]], dtype=np.int8),
        np.array([[[1.0, 0.0, 0.0], [np.nan, np.nan, np.nan]]]),
        np.array([True, False]),
        np.array([[[0.0, 0.0, 0.0], [np.nan, np.nan, np.nan]]]),
        np.array([[[1.0, 0.0], [np.nan, np.nan]]]),
        {},
    )
    loci = Loci("1", [10, 20, 30, 40])
    for mask in (_AA, _AC):
        evidence = {"C1": _calls(loci, [_AA, mask, _AA, _AA])}
        with pytest.raises(ValueError, match="incompatible with the modeled classes"):
            project_calls(block, evidence, call_threshold=0.99)

    cc = _pair(1, 1)
    evidence = {"C1": _calls(loci, [_AA, cc, _AA, _AA])}
    projected = project_calls(block, evidence, call_threshold=0.99)
    assert_array_equal(projected.allowed, [[cc, _AA]])
    assert_array_equal(projected.kinds, [[1, 1]])

    # A negative slice could otherwise select the same in-bounds raw rows.
    with pytest.raises(ValueError, match="start"):
        project_calls(replace(block, start=-3), evidence, call_threshold=0.99)


def test_certain_partial_completion_across_equal_position_checkpoints() -> None:
    pedigree, tested = nuclear(2)
    (unit,) = plan_units(pedigree, tested, max_states=4).units
    loci = Loci("1", np.arange(1, 10))
    evidence = {
        "M1": _calls(loci, [_A] * 9),
        "C1": _calls(loci, [_AA] * 9),
        "C2": _calls(loci, [_pair(2, 2)] + [_AA] * 8),
    }
    blocks = infer_unit(
        unit, pedigree, evidence, np.zeros(9), call_error=0, max_bytes=_BUDGET
    )
    for block in blocks:
        calls = project_calls(block, evidence, call_threshold=1)
        mother = block.people.index("M1")
        child = block.people.index("C2")
        loci_in_block = block.start + np.arange(len(block.modeled))
        # The first site proves that the children inherit different copies.
        assert_array_equal(
            calls.allowed[mother], np.where(loci_in_block == 0, _AG, _AA)
        )
        assert_array_equal(calls.kinds[mother], 3)
        assert_array_equal(calls.allowed[child], evidence["C2"].allowed[loci_in_block])
        assert_array_equal(calls.kinds[child], 1)
