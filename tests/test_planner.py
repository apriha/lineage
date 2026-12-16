"""Integration checks for assembling a named autosomal family result."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import replace

import numpy as np
import pytest

from lineage.maps import GeneticMap
from lineage.reconstruction import planner
from lineage.reconstruction.constraints import ProjectionResourceLimit
from lineage.reconstruction.encoding import _Calls, _DerivedCalls
from lineage.reconstruction.inference import (
    CallBlock,
    InferenceResourceLimit,
    PosteriorBlock,
    ZeroLikelihood,
)
from lineage.reconstruction.metrics import _EvaluationInput, evaluate_reconstruction
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.planner import reconstruct
from lineage.reconstruction.simulate import simulate_pedigree, synthetic_panel
from lineage.types import Loci, Sex
from tests.support.arrays import assert_read_only
from tests.support.calls import BASES, call_block, call_mask
from tests.support.pedigrees import collateral, nuclear

_MAP = GeneticMap.uniform(chromosomes=("1", "2", "10"))


def test_components_own_axes_and_untested_nondescendant_is_ineligible() -> None:
    family, _ = nuclear(2)
    pedigree = Pedigree([Person("C3", Sex.FEMALE), *reversed(family.people)])
    first = Loci("2", [1, 3], ["rs1", "rs3"])
    second = Loci("2", [2, 3], ["rs2", "rs3"])
    tenth = Loci("10", [7])
    isolated = Loci("2", [20])
    observations = {
        "M1": {"10": call_block(tenth, ["AA"]), "2": call_block(first, ["AA", "AA"])},
        "C3": {"2": call_block(isolated, ["GG"])},
        "C1": {"2": call_block(second, ["AG", "AG"])},
    }

    result = reconstruct(pedigree, observations, _MAP)

    assert tuple(result.calls) == pedigree.order
    assert tuple(result.calls["M1"]) == ("2", "10")
    assert result.plan.no_tested_descendant == ("C2",)
    assert not result.calls["C2"]
    child = result.calls["C1"]["2"]
    assert child.loci is result.calls["F1"]["2"].loci
    np.testing.assert_array_equal(child.loci.pos, [1, 2, 3])
    np.testing.assert_array_equal(child.loci.rsid, ["rs1", "rs2", "rs3"])
    np.testing.assert_array_equal(
        child.allowed, [call_mask("A|."), call_mask("AG"), call_mask("A|G")]
    )
    np.testing.assert_array_equal(result.calls["C3"]["2"].loci.pos, [20])
    for block in (child, result.calls["C3"]["2"], result.calls["F1"]["2"]):
        assert isinstance(block, _DerivedCalls)
        for array in (block.allowed, block.phase_set, block.kinds):
            assert_read_only(array)
        for array in (block.loci.pos, block.loci.rsid):
            assert_read_only(array, immutable=False)
    with pytest.raises(TypeError):
        result.calls["F1"]["2"] = child
    with pytest.raises(TypeError):
        result.calls["C1"] = {}
    np.testing.assert_array_equal(
        observations["C1"]["2"].allowed, [call_mask("AG")] * 2
    )


def test_map_absence_is_regional_when_other_chromosomes_were_requested() -> None:
    pedigree, _ = nuclear(1)
    observations = {
        "M1": {"1": call_block(Loci("1", [1]), ["AA"])},
        "C1": {"3": call_block(Loci("3", [3]), ["AG"])},
    }
    run = reconstruct(pedigree, observations, _MAP)
    assert run.calls["C1"]["3"].allowed.tolist() == [call_mask("AG")]
    assert run.calls["C1"]["1"].allowed.tolist() == [call_mask("A|.")]
    unsupported = [d for d in run.diagnostics if d.code == "unsupported_model"]
    assert len(unsupported) == 1
    assert unsupported[0].chrom == "3"
    assert unsupported[0].positions.size == 0
    assert_read_only(unsupported[0].positions)
    with pytest.raises(KeyError, match="'3'"):
        reconstruct(pedigree, {"C1": observations["C1"]}, _MAP)


@pytest.mark.parametrize(
    ("options", "error"),
    [
        ({"max_states": True}, TypeError),
        ({"max_bytes": True}, TypeError),
        ({"max_bytes": 0}, ValueError),
        ({"max_states": 0}, ValueError),
        ({"call_error": np.nan}, ValueError),
        ({"call_error": 0.5}, ValueError),
        ({"call_threshold": True}, TypeError),
        ({"call_threshold": 0.5}, ValueError),
        ({"call_threshold": np.inf}, ValueError),
        ({"cut_at": "C1"}, TypeError),
    ],
)
def test_empty_evidence_still_validates_options(options, error) -> None:
    pedigree, _ = nuclear(1)
    with pytest.raises(error):
        reconstruct(pedigree, {}, _MAP, **options)


def test_tested_eligibility_is_independent_of_available_loci() -> None:
    pedigree, _ = nuclear(1)
    result = reconstruct(pedigree, {"C1": {}}, _MAP)
    assert result.plan.no_tested_descendant == ()
    assert result.plan.units[0].tested == ("C1",)
    assert result.calls == {"F1": {}, "M1": {}, "C1": {}}
    assert result.diagnostics == ()


def test_all_observations_are_validated_before_solving(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pedigree, _ = nuclear(1)
    raw = call_block(Loci("1", [1]), ["AA"])
    observations = {"M1": {"1": raw}}
    monkeypatch.setattr(
        planner, "project_forced", lambda *args, **kwargs: pytest.fail("solver called")
    )
    derived = _DerivedCalls(raw.loci, raw.allowed, raw.phase_set, raw.kinds)
    with pytest.raises(TypeError, match="derived"):
        reconstruct(pedigree, {**observations, "C1": {"1": derived}}, _MAP)
    inferred = _Calls(raw.loci, raw.allowed, [-1], [[2, 0, 0]])
    with pytest.raises(ValueError, match="inferred"):
        reconstruct(pedigree, {**observations, "C1": {"1": inferred}}, _MAP)
    with pytest.raises(ValueError, match="chromosome"):
        reconstruct(pedigree, {**observations, "C1": {"2": raw}}, _MAP)
    with pytest.raises(ValueError, match="non-autosomal"):
        reconstruct(pedigree, {**observations, "C1": {"X": raw}}, _MAP)


@pytest.mark.parametrize(
    "malformed", [np.array([1], dtype=np.int64), np.array([[1]], dtype=np.uint32)]
)
def test_malformed_call_arrays_are_rejected_before_alignment(
    monkeypatch: pytest.MonkeyPatch, malformed: np.ndarray
) -> None:
    pedigree, _ = nuclear(1)
    calls = call_block(Loci("1", [1]), ["AA"])
    object.__setattr__(calls, "allowed", malformed)
    monkeypatch.setattr(
        planner, "align", lambda *args, **kwargs: pytest.fail("alignment called")
    )

    with pytest.raises(ValueError, match="malformed call arrays"):
        reconstruct(pedigree, {"C1": {"1": calls}}, _MAP, max_bytes=1)


def test_assertions_survive_only_where_the_source_set_fits() -> None:
    pedigree, _ = nuclear(1)
    loci = Loci("1", [1, 2, 3, 4, 5])
    mother = call_block(loci, ["AA", "GG", "..", "..", ".."])
    child = _Calls(
        loci,
        [call_mask("A|G")] * 5,
        [7, 7, 7, 8, 8],
        [[1, 4, 0]] * 5,
    )
    calls = {"M1": {"1": mother}, "C1": {"1": child}}
    result = reconstruct(pedigree, calls, _MAP, call_threshold=1)

    block = result.calls["C1"]["1"]
    np.testing.assert_array_equal(block.phase_set, [0, 0, -1, 1, 1])
    np.testing.assert_array_equal(
        block.kinds, [[1, 2, 2]] * 2 + [[1, 0, 0]] + [[1, 4, 0]] * 2
    )
    np.testing.assert_array_equal(
        block.allowed, [call_mask(x) for x in ("A|G", "G|A", "AG", "A|G", "A|G")]
    )
    conflicts = [d for d in result.diagnostics if d.code == "phase_conflict"]
    assert len(conflicts) == 1
    np.testing.assert_array_equal(conflicts[0].positions, [1, 2, 3])
    assert_read_only(conflicts[0].positions)


def test_cut_combines_forced_reports_without_propagating_through_cut() -> None:
    pedigree, _ = collateral()
    loci = Loci("1", [1, 2])
    rows = {"G1": "AG", "M1": "..", "F1": "AA", "C1": "AC", "C2": "AG"}
    observations = {
        name: {"1": call_block(loci, [value] * 2)} for name, value in rows.items()
    }
    options = {"cut_at": ("M1",), "call_threshold": 1}
    result = reconstruct(pedigree, observations, _MAP, **options)
    reordered = reconstruct(
        Pedigree(reversed(pedigree.people)),
        dict(reversed(tuple(observations.items()))),
        _MAP,
        **options,
    )

    assert result.plan.requested_cuts == ("M1",)
    assert result.calls["G2"]["1"].allowed.tolist() == [call_mask("..")] * 2
    block = result.calls["M1"]["1"]
    assert block.allowed.tolist() == [call_mask("G|C")] * 2
    assert block.kinds.tolist() == [[2, 2, 2]] * 2
    assert block.phase_set.tolist() == [0, 0]
    translate = str.maketrans(BASES, "TACG")
    permuted = reconstruct(
        pedigree,
        {
            name: {"1": call_block(loci, [row.translate(translate)] * 2)}
            for name, row in rows.items()
        },
        _MAP,
        **options,
    )
    pairs = {
        call_mask(f"{a}|{b}"): call_mask(f"{a}|{b}".translate(translate))
        for a in BASES
        for b in BASES
    }
    for name, blocks in result.calls.items():
        if not blocks:
            assert not reordered.calls[name] and not permuted.calls[name]
            continue
        original = blocks["1"]
        np.testing.assert_array_equal(
            original.allowed, reordered.calls[name]["1"].allowed
        )
        translated = [
            sum(new for old, new in pairs.items() if int(mask) & old)
            for mask in original.allowed
        ]
        np.testing.assert_array_equal(translated, permuted.calls[name]["1"].allowed)
        for run in (reordered, permuted):
            np.testing.assert_array_equal(original.kinds, run.calls[name]["1"].kinds)
            np.testing.assert_array_equal(
                original.phase_set, run.calls[name]["1"].phase_set
            )
    for run in (reordered, permuted):
        for original, other in zip(result.diagnostics, run.diagnostics, strict=True):
            assert (original.code, original.chrom, original.people, original.unit) == (
                other.code,
                other.chrom,
                other.people,
                other.unit,
            )
            np.testing.assert_array_equal(original.positions, other.positions)


def test_cut_estimates_require_agreement_with_both_units() -> None:
    pedigree, _ = collateral()
    loci = Loci("1", [1, 2, 3, 4])
    rows = {
        "G1": "AC AC .. AG",
        "G2": "AA AA .. ..",
        "M1": "AC .. .. ..",
        "U1": "AC AA .. ..",
        "F1": "AA AA AA AA",
        "C1": "AA AA AA AC",
        "C2": "AC AA AA AC",
    }
    observations = {
        name: {"1": call_block(loci, row.split())} for name, row in rows.items()
    }
    result = reconstruct(pedigree, observations, _MAP, cut_at=("M1",), call_error=0)

    # Both units estimate AA at 2. Only the lower unit estimates AA at 3.
    # At 4 its CC estimate conflicts with the upper maternal A or G.
    block = result.calls["M1"]["1"]
    assert block.allowed.tolist() == [call_mask(x) for x in ("C|A", "AA", "A.", "..")]
    assert block.kinds.tolist() == [[1, 2, 2], [3, 2, 2], [2, 0, 0], [0, 0, 0]]
    assert block.phase_set.tolist() == [0, 0, -1, -1]
    assert [(d.code, d.people, d.positions.tolist()) for d in result.diagnostics] == [
        ("unit_disagreement", ("M1",), [4])
    ]


def test_contradictory_upper_cut_does_not_give_parental_origin() -> None:
    pedigree, _ = collateral()
    loci = Loci("1", [1])
    observations = {
        name: {"1": call_block(loci, [value])}
        for name, value in {
            "G1": "AA",
            "G2": "AA",
            "M1": "AG",
            "F1": "AA",
            "C1": "AG",
        }.items()
    }
    result = reconstruct(pedigree, observations, _MAP, cut_at=("M1",), call_error=0)
    block = result.calls["M1"]["1"]

    assert block.allowed.tolist() == [call_mask("AG")]
    assert block.kinds.tolist() == [[1, 0, 0]]
    assert any(
        d.code == "contradiction" and d.people == ("M1", "G1", "G2")
        for d in result.diagnostics
    )


def test_model_cannot_supply_a_second_copy_by_intersecting_partial_calls(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pedigree, _ = nuclear(1)
    loci = Loci("1", [1, 2, 3])
    observations = {
        "M1": {"1": call_block(loci, ["AA"] * 3)},
        "C1": {"1": call_block(loci, ["AG"] * 3)},
    }
    project_calls = planner.project_calls

    def project(block: PosteriorBlock, evidence, **kwargs) -> CallBlock:
        result = project_calls(block, evidence, **kwargs)
        allowed, kinds = result.allowed.copy(), result.kinds.copy()
        row = block.people.index("F1")
        span = slice(block.start, block.start + len(block.modeled))
        allowed[row] = [call_mask("A."), call_mask("AA"), call_mask("AG")][span]
        kinds[row] = 3
        return replace(result, allowed=allowed, kinds=kinds)

    monkeypatch.setattr(planner, "project_calls", project)
    result = reconstruct(pedigree, observations, _MAP)
    father = result.calls["F1"]["1"]

    assert father.allowed.tolist() == [
        call_mask("G."),
        call_mask(".."),
        call_mask("AG"),
    ]
    assert father.kinds.tolist() == [[2, 0, 0], [0, 0, 0], [3, 0, 0]]
    conflicts = [d for d in result.diagnostics if d.code == "inference_disagreement"]
    assert len(conflicts) == 1
    assert conflicts[0].positions.tolist() == [2]


def test_one_byte_and_state_limits_keep_original_observations() -> None:
    pedigree, _ = nuclear(2)
    loci = Loci("1", [1])
    observations = {
        name: {"1": call_block(loci, [value])}
        for name, value in {"M1": "AA", "C1": "AC", "C2": "AG"}.items()
    }
    one_byte = reconstruct(pedigree, observations, _MAP, max_bytes=1)
    one_state = reconstruct(pedigree, observations, _MAP, max_states=1)
    assert one_byte.calls["F1"]["1"].allowed.tolist() == [call_mask("..")]
    assert one_state.calls["F1"]["1"].allowed.tolist() == [call_mask("CG")]
    for result in (one_byte, one_state):
        assert any(
            d.code == "resource_limit" and d.chrom == "1" and d.unit is not None
            for d in result.diagnostics
        )
        for name, blocks in observations.items():
            reported = result.calls[name]["1"]
            assert reported.kinds[0, 0] == 1
            assert reported.allowed[0] & blocks["1"].allowed[0] == reported.allowed[0]


def test_state_limit_does_not_format_an_unbounded_integer(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pedigree, _ = nuclear(1)
    loci = Loci("1", [1])
    observations = {
        "M1": {"1": call_block(loci, ["AA"])},
        "C1": {"1": call_block(loci, ["AG"])},
    }
    plan_units = planner.plan_units

    def oversized(*args, **kwargs):
        plan = plan_units(*args, **kwargs)
        return replace(plan, units=(replace(plan.units[0], states=1 << 15000),))

    monkeypatch.setattr(planner, "plan_units", oversized)
    result = reconstruct(pedigree, observations, _MAP)

    assert result.calls["F1"]["1"].allowed.tolist() == [call_mask("G.")]
    assert result.plan.units[0].states.bit_length() == 15001
    assert [d.detail for d in result.diagnostics] == [
        "Linked inference exceeds max_states"
    ]


def test_likely_error_points_to_the_raw_call_on_a_completed_pass() -> None:
    pedigree, tested = nuclear(4)
    loci = Loci("1", [10, 20, 30])
    observations = {name: {"1": call_block(loci, ["AA"] * 3)} for name in tested}
    observations["F1"] = {"1": call_block(loci, ["AA", "GG", "AA"])}

    result = reconstruct(pedigree, observations, _MAP)

    # A GG father requires all four AA calls to be errors at this marker.
    warnings = [d for d in result.diagnostics if d.code == "likely_error"]
    assert len(warnings) == 1
    assert warnings[0].people == ("F1",)
    assert warnings[0].positions.tolist() == [20]
    assert_read_only(warnings[0].positions)
    np.testing.assert_array_equal(
        result.calls["F1"]["1"].allowed, observations["F1"]["1"].allowed
    )


@pytest.mark.parametrize(
    "failure", [InferenceResourceLimit, MemoryError, ZeroLikelihood]
)
@pytest.mark.parametrize("late", [False, True])
def test_linked_failure_discards_estimates_and_warnings(
    monkeypatch: pytest.MonkeyPatch, failure: type[Exception], late: bool
) -> None:
    pedigree, _ = nuclear(1)
    loci = Loci("1", [1, 2])
    observations = {
        "M1": {"1": call_block(loci, ["AA", "AA"])},
        "C1": {"1": call_block(loci, ["AG", "AG"])},
    }
    infer_unit = planner.infer_unit
    original = []

    def fail(unit, pedigree, evidence, cm, **kwargs) -> Iterator[PosteriorBlock]:
        original.append(evidence)
        assert evidence["C1"].allowed.tolist() == [call_mask("AG")] * 2
        if late:
            yield next(infer_unit(unit, pedigree, evidence, cm, **kwargs))
        raise failure("Incomplete linked pass")

    def provisional(block: PosteriorBlock, evidence, **kwargs) -> CallBlock:
        assert evidence is original[0]
        assert set(evidence) == {"M1", "C1"}
        shape = (len(block.people), len(block.modeled))
        return CallBlock(
            np.full(shape, call_mask("GG"), dtype=np.uint32),
            np.full(shape, 3, dtype=np.uint8),
            np.ones(shape, dtype=np.bool_),
        )

    monkeypatch.setattr(planner, "infer_unit", fail)
    monkeypatch.setattr(planner, "project_calls", provisional)
    result = reconstruct(pedigree, observations, _MAP)

    assert result.calls["F1"]["1"].allowed.tolist() == [call_mask("G.")] * 2
    assert result.calls["C1"]["1"].kinds.tolist() == [[1, 2, 2]] * 2
    assert {d.code for d in result.diagnostics} == {
        "zero_likelihood" if failure is ZeroLikelihood else "resource_limit"
    }


def test_forced_failure_is_independent_of_linked_inference(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pedigree, _ = nuclear(2)
    loci = Loci("1", [1, 2])
    observations = {
        name: {"1": call_block(loci, [call] * 2)}
        for name, call in {"M1": "AA", "C1": "AC", "C2": "CC"}.items()
    }

    def fail(*args, **kwargs):
        raise ProjectionResourceLimit("Forced pass reached its byte limit")

    monkeypatch.setattr(planner, "project_forced", fail)
    result = reconstruct(pedigree, observations, _MAP, call_error=0)

    assert {d.code for d in result.diagnostics} == {"resource_limit", "zero_likelihood"}
    for name in observations:
        np.testing.assert_array_equal(
            result.calls[name]["1"].allowed, observations[name]["1"].allowed
        )


def test_forced_search_exhaustion_identifies_the_affected_positions(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pedigree = Pedigree([Person("C1", Sex.FEMALE)])
    loci = Loci("1", [1, 2])
    observations = {"C1": {"1": call_block(loci, ["AA", "AG"])}}
    project_forced = planner.project_forced

    def exhaust(*args, **kwargs):
        result = project_forced(*args, **kwargs)
        return replace(result, search_exhausted=np.array([False, True]))

    monkeypatch.setattr(planner, "project_forced", exhaust)
    result = reconstruct(pedigree, observations, _MAP)

    limits = [d for d in result.diagnostics if d.code == "resource_limit"]
    assert len(limits) == 1
    assert "Forced search" in limits[0].detail
    assert limits[0].positions.tolist() == [2]
    assert result.calls["C1"]["1"].kinds.tolist() == [[1, 0, 0]] * 2


@pytest.mark.parametrize("missing", ["F1", "M1"])
def test_seeded_simulation_recovers_and_scores_the_missing_parent(missing: str) -> None:
    pedigree, _ = nuclear(3)
    tested = tuple(name for name in pedigree.order if name != missing)
    panel = synthetic_panel(_MAP, count=384, chromosomes=("1",), seed=74)
    truth = simulate_pedigree(pedigree, panel, _MAP, tested=tested, seed=85)
    loci = panel["1"].loci
    observations = {
        name: {
            "1": call_block(
                loci, ["".join(BASES[a] for a in pair) for pair in blocks["1"].calls.T]
            )
        }
        for name, blocks in truth.observations.items()
    }

    result = reconstruct(pedigree, observations, _MAP)
    forced = reconstruct(pedigree, observations, _MAP, call_threshold=1)
    score = evaluate_reconstruction(
        _EvaluationInput(pedigree, observations, result.calls), truth
    )
    forced_score = evaluate_reconstruction(
        _EvaluationInput(pedigree, observations, forced.calls), truth
    )
    target = score.table.set_index("person").loc[missing]
    forced_target = forced_score.table.set_index("person").loc[missing]

    assert target["eligible_copies"] == 2 * len(loci.pos)
    assert target["observed_copies"] == 0
    assert target["known_copies"] > forced_target["known_copies"]
    assert target["consistency"] == 1.0
    assert target["complete_accuracy"] == 1.0
    np.testing.assert_array_equal(
        truth.panel["1"].loci.pos, result.calls[missing]["1"].loci.pos
    )
