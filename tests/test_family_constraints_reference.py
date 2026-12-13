"""Autosomal family units and single-locus Mendelian constraints."""

from collections import Counter
from itertools import permutations, product

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from lineage.reconstruction.constraints import ProjectionResourceLimit, project_forced
from lineage.reconstruction.encoding import _Calls, _DerivedCalls
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.units import count_states, plan_units
from lineage.types import Loci, Sex
from tests.support.pedigrees import collateral, connected, maternal, nuclear

_BASES = "ACGT"
_PAIRS = tuple(product(_BASES, repeat=2))
_BUDGET = 32 * 1024 * 1024


def _bit(pair):
    a, b = pair
    return 1 << (5 * _BASES.index(a) + _BASES.index(b))


def _mask(*pairs):
    return sum(_bit(pair) for pair in set(pairs))


_ANY = sum(map(_bit, _PAIRS))


def _domain(call, *, phased=False):
    if phased:
        return tuple(
            pair
            for pair in _PAIRS
            if all(
                base in (".", allele) for base, allele in zip(call, pair, strict=True)
            )
        )
    return tuple(
        pair
        for pair in _PAIRS
        if all(pair.count(base) >= call.count(base) for base in call if base != ".")
    )


def _block(loci, calls, *, phased=False):
    return _Calls(
        loci,
        np.array(
            [sum(map(_bit, _domain(call, phased=phased))) for call in calls],
            dtype=np.uint32,
        ),
        np.array([7 if phased and call != ".." else -1 for call in calls], np.int32),
        np.array(
            [
                [int(call != ".."), 4 if phased and call != ".." else 0, 0]
                for call in calls
            ],
            dtype=np.uint8,
        ),
    )


def _evidence(loci, calls):
    return {name: _block(loci, values) for name, values in calls.items()}


def _loci(n):
    return Loci("1", np.arange(101, 101 + n))


def _enumerate_viable(people, parents, domains):
    assigned = {}
    viable = dict.fromkeys(people, 0)

    def visit(i):
        if i == len(people):
            for node, pair in assigned.items():
                viable[node] |= _bit(pair)
            return
        node = people[i]
        for pair in domains[node]:
            if node in parents:
                mother, father = parents[node]
                if pair[0] not in assigned[mother] or pair[1] not in assigned[father]:
                    continue
            assigned[node] = pair
            visit(i + 1)
        assigned.pop(node, None)

    visit(0)
    return viable


def _oracle(pedigree, calls, n_loci):
    """Enumerate complete assignments of literal ordered pairs for a tiny pedigree."""
    people = []
    parents = {}
    for name in pedigree.order:
        person = pedigree[name]
        node = ("person", name)
        if person.mother is not None or person.father is not None:
            trio_parents = []
            for role in ("mother", "father"):
                parent = getattr(person, role)
                if parent is None:
                    parent_node = (f"missing-{role}", name)
                    people.append(parent_node)
                else:
                    parent_node = ("person", parent)
                trio_parents.append(parent_node)
            parents[node] = tuple(trio_parents)
        people.append(node)

    masks = {node: [] for node in people}
    contradiction = []
    trio_failures = {}
    for locus in range(n_loci):
        domains = {
            node: _domain(calls[node[1]][locus])
            if node[0] == "person" and node[1] in calls
            else _PAIRS
            for node in people
        }
        for child, (mother, father) in parents.items():
            if not any(
                x in mom and y in dad
                for (x, y), mom, dad in product(
                    domains[child], domains[mother], domains[father]
                )
            ):
                trio = child, mother, father
                trio_failures.setdefault(trio, np.zeros(n_loci, dtype=bool))[locus] = (
                    True
                )

        viable = _enumerate_viable(people, parents, domains)
        impossible = not any(viable.values())
        contradiction.append(impossible)
        for node in people:
            masks[node].append(
                sum(map(_bit, domains[node])) if impossible else viable[node]
            )
    return masks, contradiction, trio_failures


def _assert_oracle(unit, evidence, loci, pedigree, calls):
    expected, contradiction, trios = _oracle(pedigree, calls, len(loci.pos))
    result = project_forced(unit, evidence, loci, max_bytes=_BUDGET)
    assert result.loci is loci
    assert result.people == unit.people
    assert set(result.people) == set(expected)
    assert result.allowed.dtype == np.uint32
    assert result.contradiction.dtype == np.bool_
    assert not result.allowed.flags.writeable
    assert not result.contradiction.flags.writeable
    assert_array_equal(result.allowed, [expected[node] for node in result.people])
    assert_array_equal(result.contradiction, contradiction)
    assert result.trio_contradictions.keys() == trios.keys()
    for trio, bad in trios.items():
        actual = result.trio_contradictions[trio]
        assert actual.dtype == np.bool_
        assert not actual.flags.writeable
        assert_array_equal(actual, bad)
    return result


def _row(result, name):
    return result.allowed[result.people.index(("person", name))]


def _assert_layout(unit, states):
    assert isinstance(unit.people, tuple)
    assert len(set(unit.people)) == len(unit.people)
    assert (
        set(unit.people)
        == unit.parents.keys()
        == unit.original.keys()
        == unit.sexes.keys()
    )
    order = {node: i for i, node in enumerate(unit.people)}
    for child, (mother, father) in unit.parents.items():
        assert (mother is None) == (father is None)
        for parent, sex in ((mother, Sex.FEMALE), (father, Sex.MALE)):
            if parent is not None:
                assert order[parent] < order[child]
                assert unit.sexes[parent] == sex
    assert unit.founders == tuple(
        node for node in unit.people if unit.parents[node] == (None, None)
    )
    assert unit.region == "autosome"
    assert unit.states == count_states(unit.parents, unit.sexes) == states


def _signature(plan):
    return (
        tuple(
            (
                unit.id,
                unit.component,
                unit.region,
                unit.people,
                dict(unit.parents),
                dict(unit.original),
                dict(unit.sexes),
                unit.founders,
                unit.tested,
                unit.states,
            )
            for unit in plan.units
        ),
        dict(plan.components),
        plan.requested_cuts,
        plan.automatic_cuts,
        plan.no_tested_descendant,
    )


def _assert_edges(pedigree, plan):
    expected = Counter(
        (person.name, parent, slot)
        for person in pedigree.people
        for slot, parent in enumerate((person.mother, person.father))
        if parent is not None
    )
    actual = Counter(
        (unit.original[child], unit.original[parent], slot)
        for unit in plan.units
        for child, parents in unit.parents.items()
        for slot, parent in enumerate(parents)
        if parent is not None
    )
    assert actual == expected


@pytest.mark.parametrize(
    ("fixture", "cap", "expected", "cuts"),
    [
        (nuclear, 16, [16], ()),
        (collateral, 128, [128], ()),
        (connected, 2048, [16, 2048], ()),
        (connected, 128, [1, 4, 16, 128], ("M1", "M2")),
        (maternal, 512, [512], ()),
        (maternal, 128, [4, 64], ("Mother",)),
    ],
)
def test_family_state_counts(fixture, cap, expected, cuts):
    # Nuclear: 6 edges and 2 transmitting founders. Collateral: 10 and 3.
    # Connected: 16 and 5 in the larger family, 8 and 4 in the other family.
    # Its cuts leave (2, 2), (4, 2), and (10, 3) in the larger family.
    # Maternal: (12, 3) whole, then (4, 2) and (8, 2).
    pedigree, tested = fixture(3) if fixture is nuclear else fixture()
    plan = plan_units(pedigree, tested, max_states=cap)
    whole = plan_units(pedigree, tested, max_states=2048)
    units = sorted(plan.units, key=lambda unit: unit.states)
    assert len({unit.id for unit in units}) == len(units)
    assert len(units) == len(expected)
    for unit, states in zip(units, expected, strict=True):
        _assert_layout(unit, states)
        original_names = {name for name in unit.original.values() if name is not None}
        assert original_names <= set(plan.components[unit.component])
        assert set(unit.tested) == original_names.intersection(tested)
    assert plan.components == whole.components
    assert {unit.component for unit in units} == plan.components.keys()
    assert set().union(*map(set, plan.components.values())) == set(pedigree.names)
    assert plan.requested_cuts == ()
    assert plan.no_tested_descendant == ()
    assert plan.automatic_cuts == cuts
    for cut in cuts:
        upper, lower = ("upper", cut), ("lower", cut)
        (upstream,) = (unit for unit in units if upper in unit.people)
        (downstream,) = (unit for unit in units if lower in unit.people)
        assert upstream.component == downstream.component
        assert upstream.id != downstream.id
        assert upstream.original[upper] == downstream.original[lower] == cut
        assert all(parent is not None for parent in upstream.parents[upper])
        assert all(upper not in pair for pair in upstream.parents.values())
        assert downstream.parents[lower] == (None, None)
        assert any(lower in pair for pair in downstream.parents.values())
    _assert_edges(pedigree, plan)

    reordered = Pedigree(reversed(pedigree.people))
    alternative = plan_units(reordered, tuple(reversed(tested)), max_states=cap)
    assert _signature(alternative) == _signature(plan)


def test_equal_benefit_prefers_name_and_explicit_cuts_keep_order():
    pedigree = Pedigree(
        [
            Person("Gina", "Female"),
            Person("Gus", "Male"),
            Person("Bea", "Female", "Gina", "Gus"),
            Person("Ada", "Female", "Gina", "Gus"),
            Person("Carl", "Male"),
            Person("Dan", "Male"),
            Person("Rae", "Female", "Bea", "Carl"),
            Person("Sol", "Male", "Ada", "Dan"),
        ]
    )
    tested = ("Bea", "Ada", "Rae", "Sol")
    # Cutting either branch detaches a trio with one state and leaves eight states.
    for name in ("Ada", "Bea"):
        explicit = plan_units(pedigree, tested, max_states=16, cut_at=(name,))
        assert sorted(unit.states for unit in explicit.units) == [1, 8]
        assert explicit.requested_cuts == (name,)
        assert explicit.automatic_cuts == ()
    auto = plan_units(pedigree, tested, max_states=8)
    assert auto.automatic_cuts == ("Ada",)
    assert sorted(unit.states for unit in auto.units) == [1, 8]

    explicit = plan_units(pedigree, tested, max_states=16, cut_at=("Bea", "Ada"))
    assert explicit.requested_cuts == ("Bea", "Ada")
    assert explicit.automatic_cuts == ()
    assert sorted(unit.states for unit in explicit.units) == [1, 1, 4]
    _assert_edges(pedigree, explicit)


@pytest.mark.parametrize(
    ("fixture", "cut", "bad_name"),
    [
        (nuclear, ("M1",), "M1"),
        (nuclear, ("C1",), "C1"),
        (nuclear, ("Nobody",), "Nobody"),
        (collateral, ("M1",), "M1"),
        (maternal, ("Mother", "Mother"), "Mother"),
    ],
)
def test_invalid_requested_cut_names_person(fixture, cut, bad_name):
    pedigree, tested = fixture()
    with pytest.raises(ValueError, match=bad_name):
        plan_units(pedigree, tested, max_states=4096, cut_at=cut)


def test_prunes_people_with_no_tested_descendant():
    pedigree = Pedigree(
        [
            Person("Edda", "Female"),
            Person("Eli", "Male"),
            Person("Jo", "Female", "Edda", "Eli"),
            Person("Ari", "Male"),
            Person("Lio", "Female", "Jo", "Ari"),
            Person("Beth", "Female"),
        ]
    )
    original = pedigree.people
    plan = plan_units(pedigree, ("Jo",), max_states=1)
    (unit,) = plan.units
    _assert_layout(unit, 1)
    assert set(unit.original.values()) == {"Edda", "Eli", "Jo"}
    assert unit.tested == ("Jo",)
    assert set(plan.no_tested_descendant) == {"Ari", "Beth", "Lio"}
    assert pedigree.people == original
    with pytest.raises(ValueError, match="Jo"):
        plan_units(pedigree, ("Jo",), max_states=1, cut_at=("Jo",))


@pytest.mark.parametrize("invalid", [True, np.bool_(True), 0, -1, 1.0, "1"])
def test_state_and_projection_budgets_require_positive_integers(invalid):
    pedigree, tested = nuclear(1)
    with pytest.raises((TypeError, ValueError)):
        plan_units(pedigree, tested, max_states=invalid)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    with pytest.raises((TypeError, ValueError)):
        project_forced(unit, {}, _loci(1), max_bytes=invalid)


def test_two_observed_children_force_father_and_are_equivariant_under_base_relabeling():
    pedigree, tested = nuclear(2)
    (unit,) = plan_units(pedigree, tested, max_states=4).units
    relabelings = tuple(
        str.maketrans(_BASES, bases) for bases in map("".join, permutations(_BASES))
    )
    loci = _loci(len(relabelings))
    calls = {
        name: [pair.translate(t) for t in relabelings]
        for name, pair in (("M1", "AA"), ("C1", "AG"), ("C2", "AC"))
    }
    evidence = _evidence(loci, calls)
    original = {
        name: tuple(
            array.copy() for array in (block.allowed, block.phase_set, block.kinds)
        )
        for name, block in evidence.items()
    }
    result = _assert_oracle(unit, evidence, loci, pedigree, calls)

    # Both children receive A from the mother. The father must carry C and G.
    for locus, relabel in enumerate(relabelings):
        assert _row(result, "F1")[locus] == _mask(
            "CG".translate(relabel), "GC".translate(relabel)
        )
        assert _row(result, "C1")[locus] == _mask("AG".translate(relabel))
        assert _row(result, "C2")[locus] == _mask("AC".translate(relabel))
    assert not result.contradiction.any()

    reduced = {name: values for name, values in calls.items() if name != "C2"}
    relaxed = _assert_oracle(unit, _evidence(loci, reduced), loci, pedigree, reduced)
    assert not relaxed.contradiction.any()
    assert_array_equal(result.allowed & relaxed.allowed, result.allowed)
    assert np.all(_row(relaxed, "F1") != _row(result, "F1"))

    reordered = Pedigree(reversed(pedigree.people))
    (same_unit,) = plan_units(reordered, tuple(reversed(tested)), max_states=4).units
    same_evidence = dict(reversed(tuple(evidence.items())))
    repeated = _assert_oracle(same_unit, same_evidence, loci, reordered, calls)
    assert repeated.people == result.people
    assert_array_equal(repeated.allowed, result.allowed)
    for name, block in evidence.items():
        assert block.loci is loci
        for actual, before in zip(
            (block.allowed, block.phase_set, block.kinds), original[name], strict=True
        ):
            assert_array_equal(actual, before)


def test_generated_single_trio_matches_complete_exhaustive_projection():
    pedigree, _ = nuclear(1)
    tested = ("M1", "F1", "C1")
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    genotypes = ("..", "AA", "AC", "G.", "GT", "TT")
    combinations = tuple(product(genotypes, repeat=3))
    loci = _loci(len(combinations))
    calls = dict(zip(tested, zip(*combinations, strict=True), strict=True))
    _assert_oracle(unit, _evidence(loci, calls), loci, pedigree, calls)


def test_raw_phase_and_partial_order_do_not_constrain_transmission():
    pedigree, _ = nuclear(1)
    tested = ("M1", "F1", "C1")
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = _loci(4)
    calls = {
        "M1": ["AA", "AA", "CC", "AA"],
        "F1": ["GG", "TT", "GG", "AA"],
        "C1": ["AG", "A.", "C.", "AG"],
    }
    evidence = _evidence(loci, calls)
    unordered = _assert_oracle(unit, evidence, loci, pedigree, calls)
    imported = _block(loci, ["GA", ".A", "C.", "GA"], phased=True)
    evidence["C1"] = imported
    phased = _assert_oracle(unit, evidence, loci, pedigree, calls)

    # The first three child pairs follow the parental genotypes. AA/AA cannot make AG.
    assert_array_equal(phased.allowed, unordered.allowed)
    assert_array_equal(
        _row(phased, "C1"), [_mask("AG"), _mask("AT"), _mask("CG"), _mask("AG", "GA")]
    )
    assert_array_equal(phased.contradiction, [False, False, False, True])
    trio = ("person", "C1"), ("person", "M1"), ("person", "F1")
    assert set(phased.trio_contradictions) == {trio}
    assert_array_equal(phased.trio_contradictions[trio], [False, False, False, True])
    assert_array_equal(
        phased.allowed[:, 3],
        [
            _mask("AG", "GA") if node == trio[0] else _mask("AA")
            for node in phased.people
        ],
    )
    with pytest.raises(TypeError):
        phased.trio_contradictions[trio] = np.zeros(4, dtype=bool)
    assert_array_equal(imported.phase_set, [7, 7, 7, 7])
    assert_array_equal(imported.kinds, [[1, 4, 0]] * 4)


def test_incompatible_untested_parent_preserves_raw_masks_only_at_bad_locus():
    pedigree = Pedigree(
        [
            Person("Gran", "Female"),
            Person("Gramps", "Male"),
            Person("Neri", "Female", "Gran", "Gramps"),
            Person("Soren", "Male"),
            Person("Ari", "Female", "Neri", "Soren"),
        ]
    )
    calls = {
        "Gran": ["AA", "AA"],
        "Gramps": ["AA", "AA"],
        "Soren": ["GG", "GG"],
        "Ari": ["GG", "AG"],
    }
    (unit,) = plan_units(pedigree, tuple(calls), max_states=1).units
    # Four edges and three transmitting founders. The only internal person is untested.
    _assert_layout(unit, 2)
    loci = _loci(2)
    result = _assert_oracle(unit, _evidence(loci, calls), loci, pedigree, calls)
    # Neri must receive two As, so cannot give the G required at the first locus.
    # Each trio can still agree with the unobserved Neri when examined on its own.
    assert_array_equal(result.contradiction, [True, False])
    assert_array_equal(_row(result, "Neri"), [_ANY, _mask("AA")])
    assert_array_equal(_row(result, "Ari"), [_mask("GG"), _mask("AG")])
    assert result.trio_contradictions == {}


def test_half_siblings_have_distinct_missing_parents():
    pedigree = Pedigree(
        [
            Person("Mara", "Female"),
            Person("Nico", "Male", mother="Mara"),
            Person("Ona", "Female", mother="Mara"),
        ]
    )
    calls = {"Mara": ["AA", "CC"], "Nico": ["AC", "CT"], "Ona": ["AG", "CG"]}
    (unit,) = plan_units(pedigree, tuple(calls), max_states=2).units
    # Four edges, including two distinct missing fathers, and three founders.
    _assert_layout(unit, 2)
    nico_father = ("missing-father", "Nico")
    ona_father = ("missing-father", "Ona")
    for child, father in (("Nico", nico_father), ("Ona", ona_father)):
        assert unit.parents[("person", child)] == (("person", "Mara"), father)
        assert unit.original[father] is None
    loci = _loci(2)
    result = _assert_oracle(unit, _evidence(loci, calls), loci, pedigree, calls)
    # Nico's father carries C then T. Ona's father carries G at both loci.
    assert_array_equal(
        result.allowed[result.people.index(nico_father)],
        [sum(map(_bit, _domain("C."))), sum(map(_bit, _domain("T.")))],
    )
    assert_array_equal(
        result.allowed[result.people.index(ona_father)],
        [sum(map(_bit, _domain("G.")))] * 2,
    )
    assert not result.contradiction.any()


def test_repeated_ancestor_is_shared_and_reconnecting_cut_is_illegal():
    pedigree = Pedigree(
        [
            Person("Iona", "Female"),
            Person("Orin", "Male"),
            Person("Mira", "Female", "Iona", "Orin"),
            Person("Theo", "Male", "Iona", "Orin"),
            Person("Vera", "Female", "Mira", "Theo"),
        ]
    )
    calls = {
        "Iona": ["..", "T.", "TT"],
        "Orin": ["AA", "AA", "CC"],
        "Mira": ["AC", "AC", ".."],
        "Theo": ["AG", "AG", ".."],
        "Vera": ["CG", "CG", "CC"],
    }
    tested = tuple(calls)
    plan = plan_units(pedigree, tested, max_states=1)
    (unit,) = plan.units
    assert plan.automatic_cuts == ()
    _assert_layout(unit, 16)
    _assert_edges(pedigree, plan)
    assert tuple(unit.original.values()).count("Iona") == 1
    # Mira's parents still reach her child through Theo after a proposed split.
    with pytest.raises(ValueError, match="Mira"):
        plan_units(pedigree, tested, max_states=16, cut_at=("Mira",))

    loci = _loci(3)
    result = _assert_oracle(unit, _evidence(loci, calls), loci, pedigree, calls)
    # Mira and Theo receive C and G from Iona, requiring both copies from her.
    # Her observed T makes that impossible only at locus 1.
    assert_array_equal(
        _row(result, "Iona"),
        [_mask("CG", "GC"), sum(map(_bit, _domain("T."))), _mask("TT")],
    )
    assert_array_equal(
        _row(result, "Vera"), [_mask("CG"), _mask("CG", "GC"), _mask("CC")]
    )
    assert_array_equal(result.contradiction, [False, True, False])
    assert result.trio_contradictions == {}


def test_all_uncalled_and_tiny_budget():
    pedigree, tested = nuclear(2)
    (unit,) = plan_units(pedigree, tested, max_states=np.int64(4)).units
    loci = _loci(2)
    assert "M1" in unit.tested
    calls = {"M1": ["..", ".."]}
    evidence = _evidence(loci, calls)
    result = _assert_oracle(unit, evidence, loci, pedigree, calls)
    assert_array_equal(result.allowed, np.full((4, 2), _ANY, dtype=np.uint32))
    without_blocks = project_forced(unit, {}, loci, max_bytes=np.int64(_BUDGET))
    assert_array_equal(without_blocks.allowed, result.allowed)
    assert not result.contradiction.any()
    assert result.trio_contradictions == {}
    assert issubclass(ProjectionResourceLimit, MemoryError)
    with pytest.raises(ProjectionResourceLimit):
        project_forced(unit, evidence, loci, max_bytes=1)


def test_rejects_untested_evidence_and_distinct_locus_axis():
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = _loci(1)
    for name in ("F1", "Outside"):
        with pytest.raises((TypeError, ValueError)):
            project_forced(unit, {name: _block(loci, [".."])}, loci, max_bytes=_BUDGET)
    separate_axis = _loci(1)
    with pytest.raises((TypeError, ValueError)):
        project_forced(
            unit, {"M1": _block(separate_axis, ["AA"])}, loci, max_bytes=_BUDGET
        )


@pytest.mark.parametrize(
    ("block_type", "phase_set", "kinds"),
    [
        (_Calls, -1, [2, 0, 0]),
        (_Calls, -1, [3, 0, 0]),
        (_Calls, 4, [1, 2, 0]),
        (_Calls, 4, [1, 3, 0]),
        (_Calls, 4, [1, 4, 2]),
        (_Calls, 4, [1, 4, 3]),
        (_DerivedCalls, -1, [1, 0, 0]),
        (_DerivedCalls, -1, [0, 0, 0]),
    ],
)
def test_rejects_family_derived_evidence(block_type, phase_set, kinds):
    pedigree, tested = nuclear(1)
    (unit,) = plan_units(pedigree, tested, max_states=1).units
    loci = _loci(1)
    allowed = _mask("AA") if kinds[0] else _ANY
    block = block_type(loci, [allowed], [phase_set], [kinds])
    with pytest.raises((TypeError, ValueError)):
        project_forced(unit, {"M1": block}, loci, max_bytes=_BUDGET)
