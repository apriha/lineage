"""Regression tests for autosomal genotype projection and unit planning."""

from __future__ import annotations

import numpy as np
import pytest

from lineage.reconstruction.constraints import ProjectionResourceLimit, project_forced
from lineage.reconstruction.encoding import _CARRIES, _TWO_ANY, _Calls, _pair
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.units import Unit, plan_units
from lineage.types import Loci
from tests.support.arrays import assert_read_only
from tests.support.pedigrees import nuclear


@pytest.fixture
def singleton() -> Unit:
    pedigree = Pedigree([Person("C1", "Female")])
    (unit,) = plan_units(pedigree, ("C1",), max_states=1).units
    return unit


def test_family_constraints_detect_conflict_between_compatible_trios() -> None:
    # The siblings both inherit G from their mother. To give their child A and C,
    # they must inherit both A and C from their father, one base per sibling.
    pedigree = Pedigree(
        [
            Person("G1", "Female"),
            Person("G2", "Male"),
            Person("M1", "Female", "G1", "G2"),
            Person("F1", "Male", "G1", "G2"),
            Person("C1", "Female", "M1", "F1"),
        ]
    )
    (unit,) = plan_units(pedigree, ("G1", "G2", "C1"), max_states=1).units
    loci = Loci("1", [10, 20])
    ac = _pair(0, 1) | _pair(1, 0)
    gg = _pair(2, 2)
    with_g = _CARRIES[2] & _TWO_ANY
    evidence = {
        "G1": _Calls(loci, [gg, gg], [-1, -1], [[1, 0, 0], [1, 0, 0]]),
        "G2": _Calls(loci, [with_g, _TWO_ANY], [-1, -1], [[1, 0, 0], [0, 0, 0]]),
        "C1": _Calls(loci, [ac, ac], [-1, -1], [[1, 0, 0], [1, 0, 0]]),
    }
    result = project_forced(unit, evidence, loci, max_bytes=1024**2)
    np.testing.assert_array_equal(result.contradiction, [True, False])
    assert not result.trio_contradictions
    by_name = dict(zip(result.people, result.allowed, strict=True))
    np.testing.assert_array_equal(by_name["person", "G2"], [with_g, ac])
    np.testing.assert_array_equal(
        by_name["person", "M1"], [_TWO_ANY, _pair(2, 0) | _pair(2, 1)]
    )

    # Allow three scans of the six links so narrowing starts before the budget runs out.
    limited = project_forced(
        unit, evidence, loci, max_bytes=1024**2, max_edge_checks=18
    )
    np.testing.assert_array_equal(limited.search_exhausted, [True, True])
    np.testing.assert_array_equal(limited.contradiction, [False, False])
    assert not limited.trio_contradictions
    raw = dict(zip(limited.people, limited.allowed, strict=True))
    np.testing.assert_array_equal(raw["person", "M1"], [_TWO_ANY, _TWO_ANY])
    np.testing.assert_array_equal(raw["person", "C1"], [ac, ac])


def test_empty_locus_axis_respects_workspace_limit(singleton: Unit) -> None:
    loci = Loci("1", [])
    with pytest.raises(ProjectionResourceLimit):
        project_forced(singleton, {}, loci, max_bytes=1)
    result = project_forced(singleton, {}, loci, max_bytes=1024**2)
    assert result.loci is loci
    assert result.allowed.shape == (1, 0)
    assert result.contradiction.shape == (0,)


@pytest.mark.parametrize(
    ("bad_field", "error_type", "match"),
    [
        ("name", ValueError, "outside the unit's tested people"),
        ("block", TypeError, "must be a _Calls block"),
        ("axis", ValueError, "must share the supplied Loci axis"),
    ],
)
def test_invalid_evidence_is_reported_before_a_tiny_memory_budget(
    singleton: Unit, bad_field: str, error_type: type[Exception], match: str
) -> None:
    loci = Loci("1", [10])
    axis = Loci("1", [10]) if bad_field == "axis" else loci
    calls = _Calls(axis, [_pair(0, 0)], [-1], [[1, 0, 0]])
    name = "Nobody" if bad_field == "name" else "C1"
    with pytest.raises(error_type, match=match):
        project_forced(
            singleton,
            {name: object() if bad_field == "block" else calls},
            loci,
            max_bytes=100,
        )


def test_projection_reports_actual_allocation_failure(
    singleton: Unit,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    loci = Loci("1", [10])
    failure = MemoryError("allocation failed")

    def fail_allocation(*args: object, **kwargs: object) -> None:
        raise failure

    with (
        monkeypatch.context() as during_projection,
        pytest.raises(ProjectionResourceLimit, match="allocate") as error,
    ):
        during_projection.setattr(np, "full", fail_allocation)
        project_forced(singleton, {}, loci, max_bytes=1024**2)
    assert error.value.__cause__ is failure


def test_tested_and_cut_people_must_be_names() -> None:
    person = Person("C1", "Female")
    pedigree = Pedigree([person])
    with pytest.raises(TypeError, match="tested must contain str names"):
        plan_units(pedigree, (person,), max_states=1)
    with pytest.raises(TypeError, match="cut_at must contain str names"):
        plan_units(pedigree, ("C1",), max_states=1, cut_at=(person,))
    with pytest.raises(ValueError, match="Tested person 'C1' is repeated"):
        plan_units(pedigree, ("C1", "C1"), max_states=1)


@pytest.mark.parametrize("supplied", [False, True])
def test_no_observations_only_require_output_workspace(supplied: bool) -> None:
    children = tuple(f"C{i}" for i in range(3000))
    pedigree = Pedigree(
        [
            Person("M1", "Female"),
            Person("F1", "Male"),
            *(Person(name, "Female", "M1", "F1") for name in children),
        ]
    )
    plan = plan_units(pedigree, children, max_states=128)
    (unit,) = plan.units
    assert plan.automatic_cuts == ()
    assert unit.states == 1 << (2 * len(children) - 2)
    loci = Loci("1", [10])
    evidence = (
        {children[0]: _Calls(loci, [_TWO_ANY], [-1], [[0, 0, 0]])} if supplied else {}
    )
    result = project_forced(unit, evidence, loci, max_bytes=64 * 1024)
    assert result.allowed.shape == (3002, 1)
    assert (result.allowed == _TWO_ANY).all()


def test_reports_trio_conflicts_and_exhaustion_across_blocks() -> None:
    pedigree, _ = nuclear(2)
    (unit,) = plan_units(pedigree, pedigree.names, max_states=1).units
    locus_count, conflict_index = 4100, 4098
    repeated_indices = [2, 4096]
    first_conflicts = [1, 9, conflict_index]
    second_conflicts = [9, 20]
    all_conflicts = sorted(set(first_conflicts + second_conflicts))
    loci = Loci("1", np.arange(1, locus_count + 1))
    aa, ga = _pair(0, 0), _pair(2, 0)
    ag = _pair(0, 2) | ga

    def calls(mask: int, indices: list[int], *, phased: bool = False) -> _Calls:
        masks = np.full(locus_count, _TWO_ANY, dtype=np.uint32)
        masks[indices] = mask
        kinds = np.zeros((locus_count, 3), dtype=np.uint8)
        kinds[indices, 0] = 1
        phase_sets = np.full(locus_count, -1)
        if phased:
            kinds[indices, 1] = 4
            phase_sets[indices] = 0
        return _Calls(loci, masks, phase_sets, kinds)

    child = calls(ga, repeated_indices + first_conflicts, phased=True)
    evidence = {
        "M1": calls(aa, repeated_indices + all_conflicts),
        "F1": calls(aa, all_conflicts),
        "C1": child,
        "C2": calls(ag, second_conflicts),
    }
    result = project_forced(unit, evidence, loci, max_bytes=1024**2)
    limited = project_forced(unit, evidence, loci, max_bytes=1024**2, max_edge_checks=1)
    for projection in (result, limited):
        np.testing.assert_array_equal(
            np.flatnonzero(projection.contradiction), all_conflicts
        )
        for name, indices in (("C1", first_conflicts), ("C2", second_conflicts)):
            trio = (("person", name), ("person", "M1"), ("person", "F1"))
            flags = projection.trio_contradictions[trio]
            np.testing.assert_array_equal(np.flatnonzero(flags), indices)
            assert_read_only(flags)
    assert not result.search_exhausted.any()
    np.testing.assert_array_equal(
        np.flatnonzero(limited.search_exhausted), repeated_indices
    )
    raw_by_person = {"C1": ag, "C2": _TWO_ANY, "M1": aa, "F1": _TWO_ANY}
    np.testing.assert_array_equal(
        limited.allowed[:, repeated_indices],
        [[raw_by_person[name]] * len(repeated_indices) for _, name in limited.people],
    )
    child_index = result.people.index(("person", "C1"))
    np.testing.assert_array_equal(
        result.allowed[child_index, conflict_index - 1 : conflict_index + 2],
        [_TWO_ANY, ag, _TWO_ANY],
    )
    for array in (result.allowed, result.contradiction, limited.search_exhausted):
        assert_read_only(array)

    phase_sets = child.phase_set.copy()
    phase_sets[conflict_index] = -2
    with pytest.raises(ValueError, match=rf"locus {conflict_index} has -2"):
        _Calls(loci, child.allowed, phase_sets, child.kinds)


@pytest.mark.parametrize(
    ("invalid", "error_type"),
    [
        (False, TypeError),
        (np.bool_(True), TypeError),
        (np.timedelta64(1, "ns"), TypeError),
        (1.5, TypeError),
        (0, ValueError),
    ],
)
def test_work_budget_requires_positive_integer(
    singleton: Unit, invalid: object, error_type: type[Exception]
) -> None:
    with pytest.raises(error_type, match="max_edge_checks"):
        project_forced(
            singleton, {}, Loci("1", [10]), max_bytes=1024**2, max_edge_checks=invalid
        )


def test_bare_name_arguments_require_a_collection() -> None:
    pedigree = Pedigree([Person("C1", "Female")])
    with pytest.raises(TypeError, match=r"tested.*use \(name,\)"):
        plan_units(pedigree, "C1", max_states=1)
    with pytest.raises(TypeError, match=r"cut_at.*use \(name,\)"):
        plan_units(pedigree, ("C1",), max_states=1, cut_at="C1")


def test_explicit_cut_projects_each_side_from_its_own_observations() -> None:
    pedigree = Pedigree(
        [
            Person("G1", "Female"),
            Person("G2", "Male"),
            Person("M1", "Female", "G1", "G2"),
            Person("F1", "Male"),
            Person("C1", "Female", "M1", "F1"),
        ]
    )
    plan = plan_units(pedigree, ("G1", "M1", "F1", "C1"), max_states=64, cut_at=("M1",))
    upper = next(unit for unit in plan.units if ("upper", "M1") in unit.people)
    lower = next(unit for unit in plan.units if ("lower", "M1") in unit.people)
    loci = Loci("1", [10])
    aa, ag = _pair(0, 0), _pair(0, 2) | _pair(2, 0)
    evidence = {
        "G1": _Calls(loci, [aa], [-1], [[1, 0, 0]]),
        "M1": _Calls(loci, [_TWO_ANY], [-1], [[0, 0, 0]]),
        "F1": _Calls(loci, [aa], [-1], [[1, 0, 0]]),
        "C1": _Calls(loci, [ag], [-1], [[1, 0, 0]]),
    }
    assert set(upper.tested) == {"G1", "M1"}
    assert set(lower.tested) == {"M1", "F1", "C1"}
    for unit, occurrence, expected in (
        (upper, ("upper", "M1"), sum(_pair(0, base) for base in range(4))),
        (lower, ("lower", "M1"), _CARRIES[2] & _TWO_ANY),
    ):
        local = {name: evidence[name] for name in unit.tested}
        result = project_forced(unit, local, loci, max_bytes=1024**2)
        assert result.allowed[unit.people.index(occurrence), 0] == expected
        assert not result.contradiction.any()
        assert not result.search_exhausted.any()
