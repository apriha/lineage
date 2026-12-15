"""Exact autosomal examples using absolute transmissions and explicit founder draws."""

from __future__ import annotations

from itertools import combinations_with_replacement, product
from math import exp, prod

import numpy as np
import pytest

from lineage.reconstruction.constraints import project_forced
from lineage.reconstruction.encoding import _Calls, _DerivedCalls
from lineage.reconstruction.inference import (
    PosteriorBlock,
    ZeroLikelihood,
    infer_unit,
    project_calls,
)
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.units import plan_units
from lineage.types import Loci, Sex
from tests.support.calls import BASES, call_block, call_mask
from tests.support.pedigrees import nuclear

PAIRS = tuple(combinations_with_replacement(range(3), 2))
BUDGET = 512 * 1024**2
PARENTS = ("M1", "F1")


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-11, equal_nan=True)


def _family(pedigree, names):
    (unit,) = plan_units(pedigree, names, max_states=4096).units
    return unit


def _absolute_states(unit):
    """Each edge chooses independently, including the first child of each founder."""
    founders = {p: (2 * i, 2 * i + 1) for i, p in enumerate(unit.founders)}
    children = [p for p in unit.people if p not in founders]
    assert len(founders) <= 4 and len(children) <= 5
    bits = list(product((0, 1), repeat=2 * len(children)))
    states = []
    for choices in bits:
        copies = founders.copy()
        edge = iter(choices)
        for child in children:
            copies[child] = tuple(copies[p][next(edge)] for p in unit.parents[child])
        states.append(
            {unit.original[p]: copies[p] for p in unit.people if unit.original[p]}
        )
    # Each person's two rows give the founder identities for every state.
    copies = {p: np.array([state[p] for state in states]).T for p in states[0]}
    return np.array(bits), copies


def _outcomes(observation, copies, draws, error):
    """Enumerate the complete call, then the retained position for a partial."""
    if not observation:
        yield 1.0, ()
        return
    truth = [draws[i] for i in copies]
    for call in ((0, 0), (0, 1), (1, 1)):
        if len(observation) == 2 and call != observation:
            continue
        correct = truth[0] + truth[1] == sum(call)
        probability = np.where(correct, 1 - error, error / 2)
        if len(observation) == 2:
            yield probability, [(i, correct) for i in copies]
        else:
            # For a correct call use physical copy indices, even for a homozygote.
            for i in (0, 1):
                allele = np.where(correct, truth[i], call[i])
                retained = allele == observation[0]
                yield probability * retained / 2, [(copies[i], correct)]


def _tally(totals, site, copies, draws, outcome, weight, queries):
    # Use a separate truth value for each founder identity, state and draw.
    states = np.arange(len(weight))
    supported = np.zeros((len(draws), *weight.shape), dtype=bool)
    for _, events in outcome:
        for identity, correct in events:
            supported[identity, states] |= correct

    dosage, facts = {}, {}
    for name, (x, y) in copies.items():
        a, b = draws[x], draws[y]
        sx, sy = supported[x, states], supported[y, states]
        dosage[name] = d = a + b
        facts[name] = {k: (d == k) & sx & sy for k in range(3)}
        facts[name]["has0"] = ((a == 0) & sx) | ((b == 0) & sy)
        facts[name]["has1"] = ((a == 1) & sx) | ((b == 1) & sy)
        facts[name][None] = True
        for k in range(3):
            totals[name][site, :, k] += (weight * (d == k)).sum(axis=1)
        for j, fact in enumerate((0, 1, 2, "has0", "has1"), 3):
            totals[name][site, :, j] += (weight * facts[name][fact]).sum(axis=1)

    for pair, queries_for_pair in queries.items():
        p, q = pair
        low = np.minimum(dosage[p], dosage[q])
        high = np.maximum(dosage[p], dosage[q])
        for j, (a, b) in enumerate(PAIRS):
            event = (low == a) & (high == b)
            totals[pair][site, :, j] += (weight * event).sum(axis=1)
        for j, (a, b) in enumerate(queries_for_pair, 6):
            event = (facts[p][a] & facts[q][b]) | (facts[p][b] & facts[q][a])
            totals[pair][site, :, j] += (weight * event).sum(axis=1)


def _reference(unit, rows, cm, error, queries):
    bits, copies = _absolute_states(unit)
    shape = (len(cm), len(bits))
    totals = {name: np.zeros((*shape, 8)) for name in copies}
    totals.update({pair: np.zeros((*shape, 6 + len(q))) for pair, q in queries.items()})
    emission = np.ones(shape)
    classes = np.full((len(cm), 2), -2)
    # Each column is an explicit draw of all founder copies. Evaluate every
    # (absolute state, draw) together, summing draws only after checking support.
    draws = np.array(
        list(product((0, 1), repeat=2 * len(unit.founders))), dtype=np.int8
    ).T
    for site in range(len(cm)):
        raw = {p: sorted(c for c in row[site] if c in BASES) for p, row in rows.items()}
        bases = sorted(set().union(*raw.values()))
        if len(bases) not in (1, 2):
            continue  # unit emission, including any transition across this site
        classes[site] = [BASES.index(c) for c in bases] + [-1] * (2 - len(bases))
        observed = {p: tuple(bases.index(c) for c in call) for p, call in raw.items()}
        emission[site] = 0
        factors = [
            _outcomes(call, copies[p], draws, error) for p, call in observed.items()
        ]
        for outcome in product(*factors):
            weight = prod(prob for prob, _ in outcome) / draws.shape[1]
            if np.any(weight):
                emission[site] += weight.sum(axis=1)
                _tally(totals, site, copies, draws, outcome, weight, queries)

    # Each entry multiplies independent flip/stay probabilities over ALL edges.
    flips = (bits[:, None, :] != bits[None, :, :]).sum(axis=2)
    transitions = []
    for delta in np.diff(cm):
        r = (1 - exp(-2 * delta / 100)) / 2
        transitions.append(r**flips * (1 - r) ** (bits.shape[1] - flips))
    left = np.full(shape, 1 / len(bits))
    right = np.ones(shape)
    for i, matrix in enumerate(transitions):
        left[i + 1] = (left[i] * emission[i]) @ matrix
    for i in reversed(range(len(transitions))):
        right[i] = transitions[i] @ (emission[i + 1] * right[i + 1])

    # Exclude the local emission from both messages. Each local tally already
    # includes it, restricted to the event in that column.
    weights = left * right
    weights /= (weights * emission).sum(axis=1, keepdims=True)
    posterior = {}
    for key, values in totals.items():
        posterior[key] = np.einsum("ij,ijk->ik", weights, values)
        posterior[key][classes[:, 0] == -2] = np.nan
    return classes, posterior


def _check(pedigree, data, *, error=0.0, cm=None, queries=None, threshold=0.99):
    """Compare every marker as delivered, without assuming a replay block order."""
    queries = queries or {}
    unit = _family(pedigree, tuple(data))
    rows = {p: row.split() for p, row in data.items() if row is not None}
    if cm is None:
        cm = np.arange(len(next(iter(rows.values()))))
    cm = np.asarray(cm, dtype=np.float64)
    loci = Loci("1", np.arange(1, len(cm) + 1))
    evidence = {p: call_block(loci, row) for p, row in rows.items()}
    classes, expected = _reference(unit, rows, cm, error, queries)
    people = tuple(unit.original[p] for p in unit.people if unit.original[p])
    actual = {k: np.empty_like(v) for k, v in expected.items()}
    calls = {p: np.empty((len(cm), 3), dtype=int) for p in people}
    seen = np.zeros(len(cm), dtype=int)
    for block in infer_unit(
        unit,
        pedigree,
        evidence,
        cm,
        call_error=error,
        max_bytes=BUDGET,
        couples=queries,
    ):
        assert block.people == people
        assert block.couples.keys() == queries.keys()
        stop = block.start + len(block.modeled)
        assert 0 <= block.start < stop <= len(cm)
        sites = slice(block.start, stop)
        seen[sites] += 1
        np.testing.assert_array_equal(block.classes, classes[sites])
        np.testing.assert_array_equal(block.modeled, classes[sites, 0] != -2)
        called = project_calls(block, evidence, call_threshold=threshold)
        for i, name in enumerate(people):
            actual[name][sites] = np.column_stack(
                (
                    block.genotype[i],
                    block.supported_genotype[i],
                    block.supported_allele[i],
                )
            )
            calls[name][sites] = np.column_stack(
                (called.allowed[i], called.kinds[i], called.likely_error[i])
            )
        for pair, result in block.couples.items():
            actual[pair][sites] = np.column_stack((result.dosage, result.supported))
    np.testing.assert_array_equal(seen, np.ones(len(cm)))
    for key in expected:
        _close(actual[key], expected[key])
    return actual, calls


@pytest.mark.parametrize("error", [0.0, 0.12])
@pytest.mark.parametrize("known,anchor", [("A", "GG"), ("G", "AA")])
def test_partial_likelihood_and_retention(error, known, anchor):
    pedigree, _ = nuclear(1)
    data = {"M1": f"{known}.", "F1": anchor, "C1": ".."}
    result, _ = _check(pedigree, data, error=error)
    # The other founder supplies the second class independently. For xx, xy, yy
    # the chance of retaining x is (1-e)+e/4, (1-e)/2+e/2, e/2+e/4.
    # Multiply by (1/4,1/2,1/4) and divide by P(x/.)=1/2.
    posterior = [0.5 - 3 * error / 8, 0.5, 3 * error / 8]
    support = [1 - error, 0]
    if known == "G":
        posterior.reverse()
        support.reverse()
    _close(result["M1"][0], [*posterior, 0, 0, 0, *support])


@pytest.mark.parametrize("error", [0.0, 0.08])
def test_one_partial_child_supports_only_one_parent_per_outcome(error):
    pedigree, _ = nuclear(1)
    queries = {PARENTS: [("has0", "has0"), (None, "has0"), (None, 0)]}
    result, _ = _check(pedigree, {"C1": "C."}, error=error, queries=queries)
    # Each transmitted allele is C with probability 3/4-3e/8, averaging the
    # child's dosage. Its untransmitted homolog is fair. Only a correct retained
    # copy supports a parent, equally likely to be maternal or paternal.
    p = 0.75 - 3 * error / 8
    for name in PARENTS:
        _close(result[name][0], [p / 2, 0.5, (1 - p) / 2, 0, 0, 0, (1 - error) / 2, 0])
    _close(result[PARENTS][0, 6:], [0, 1 - error, 0])


def test_partial_and_complete_input_order_and_asserted_phase_do_not_inform():
    pedigree, _ = nuclear(2)
    data = {"M1": "AG AG AG", "C1": "A. G. AG", "C2": "AA GG AG"}
    queries = {("M1", "C1"): [(1, 1), ("has0", "has1"), (1, "has0"), (None, 0)]}
    expected, _ = _check(pedigree, data, error=0.03, queries=queries)
    # Each ordered pair or partial here has the same unordered multiset.
    for row in ("A|. G|. G|A", ".|A .|G A|G"):
        phased = {**data, "M1": "G|A A|G G|A", "C1": row}
        observed, _ = _check(pedigree, phased, error=0.03, queries=queries)
        for name in expected:
            _close(observed[name], expected[name])


def _single_marker(pedigree, calls):
    unit = _family(pedigree, ("C1",))
    evidence = {"C1": calls}
    return infer_unit(
        unit, pedigree, evidence, np.zeros(1), call_error=0, max_bytes=BUDGET
    )


def test_one_copy_is_not_a_partial_autosomal_observation():
    pedigree = Pedigree([Person("C1", Sex.MALE)])
    # Bit (A, ABSENT) represents a whole one-copy call, never A/.
    with pytest.raises(ValueError, match="Only X can have one copy"):
        _Calls(Loci("1", [5_000_000]), [1 << 4], [-1], [[1, 0, 0]])
    calls = _Calls(Loci("X", [5_000_000]), [1 << 4], [-1], [[1, 0, 0]])
    with pytest.raises(ValueError):
        list(_single_marker(pedigree, calls))


@pytest.mark.parametrize("error", [0.0, 0.035])
def test_consistent_trio_and_sibling(error):
    pedigree, _ = nuclear(2)
    data = {"M1": "AA", "C1": "AG", "C2": "AA"}
    result, _ = _check(pedigree, data, error=error)
    if error == 0:
        # The children require paternal G and A on distinct copies.
        _close(result["F1"][0], [0, 1, 0, 0, 1, 0, 1, 1])


@pytest.mark.parametrize("child", ["AG", "G."])
def test_conflicts_with_and_without_error(child):
    pedigree, _ = nuclear(1)
    # With two AA parents no G can reach the child. At positive error the
    # model sums over errors in any of the three observed genotypes.
    data = {"M1": "AA AA", "F1": "AA AA", "C1": f"AA {child}"}
    error = 0.04
    result, calls = _check(pedigree, data, error=error)
    # For each parent P(transmit G, observe AA) = e/4 and P(observe AA)
    # = 1/4 + e/8. Their two transmissions are independent before C1's call.
    p = error / (1 + error / 2)
    prior = np.array([(1 - p) ** 2, 2 * p * (1 - p), p**2])
    likelihood = [0.02, 0.96, 0.02] if child == "AG" else [0.03, 0.5, 0.97]
    weights = prior * likelihood
    _close(result["C1"][1, :3], weights / weights.sum())
    assert calls["C1"][1, 0] == call_mask(child)
    unit = _family(pedigree, tuple(data))
    loci = Loci("1", [1, 2])
    evidence = {name: call_block(loci, line.split()) for name, line in data.items()}
    with pytest.raises(ZeroLikelihood):
        blocks = infer_unit(
            unit, pedigree, evidence, np.arange(2.0), call_error=0, max_bytes=BUDGET
        )
        next(blocks)


@pytest.mark.parametrize(
    "error, threshold, expected, kind",
    [(0.0, 1.0, "G.", 3), (1e-8, 1.0, "..", 0), (1e-8, 0.99, "G.", 3)],
)
def test_parent_allele_at_certainty_requires_a_correct_child_call(
    error, threshold, expected, kind
):
    pedigree, _ = nuclear(2)
    # A single correct GG supports G in each parent. Both calls can be wrong
    # at positive error, though that takes two errors. Even when both are
    # right, the siblings may have received the same copy from each parent.
    data = {"C1": "GG", "C2": "GG"}
    _, calls = _check(pedigree, data, error=error, threshold=threshold)
    for parent in PARENTS:
        assert calls[parent][0].tolist() == [call_mask(expected), kind, 0]


@pytest.mark.parametrize("distance", [0.0, 1e-15, 1e-322])
def test_parent_homozygote_at_certainty_requires_no_possible_recombination(distance):
    pedigree, _ = nuclear(2)
    data = {"C1": "AA AA", "C2": "GG AA"}
    # Opposite homozygotes require distinct parental copies at site one.
    # With no recombination both copies must carry A at site two. At any
    # positive distance one flip can leave a copy unseen, however rarely.
    certain = "AA" if distance == 0 else "A."
    for threshold, expected in [(1.0, certain), (0.99, "AA")]:
        _, calls = _check(pedigree, data, cm=[0, distance], threshold=threshold)
        for parent in PARENTS:
            assert calls[parent][1].tolist() == [call_mask(expected), 3, 0]


def test_positive_error_blocks_certain_completion_of_a_partial():
    pedigree, _ = nuclear(1)
    data = {"M1": "AA", "F1": "GG", "C1": "A."}
    # A true AA father miscalled as GG permits an AA child with a correct
    # retained A. That outcome alone rules out a certain AG completion.
    for threshold, expected, kind in [(1.0, "A.", 1), (0.99, "AG", 3)]:
        _, calls = _check(pedigree, data, error=1e-20, threshold=threshold)
        assert calls["C1"][0].tolist() == [call_mask(expected), kind, 0]


def test_same_base_on_a_different_founder_copy_is_not_support():
    pedigree, _ = nuclear(1)
    result, calls = _check(pedigree, {"C1": "CC"})
    # One copy from each parent is C. Even in the half of draws where its
    # homolog is also C, the child's call never observes that homolog.
    for parent in PARENTS:
        _close(result[parent][0], [0.5, 0.5, 0, 0, 0, 0, 1, 0])
        assert calls[parent][0].tolist() == [call_mask("C."), 3, 0]


def test_joint_parent_dosages_do_not_factor():
    pedigree, _ = nuclear(1)
    facts = [("has0", "has1"), ("has0", "has0"), (None, 1), (None, "has1")]
    result, _ = _check(pedigree, {"C1": "AG"}, queries={PARENTS: facts})
    # One transmitted A and one G. The two fair, untransmitted copies give
    # four equally likely sorted pairs, with no support for a full parent.
    _close(result[PARENTS][0], [0, 0.25, 0.25, 0.25, 0.25, 0, 1, 0, 0, 1])


def test_overlapping_swapped_couple_facts_count_each_assignment_once():
    pedigree, _ = nuclear(2)
    facts = [(1, 1), ("has0", "has1"), (1, "has0"), ("has1", None), (0, None)]
    siblings = ("C2", "C1")
    queries = {PARENTS: facts, siblings: [(0, 2), (2, 0), ("has1", "has0")]}
    result, _ = _check(pedigree, {"C1": "AA", "C2": "GG"}, queries=queries)
    # Each parent supplied A and G. Both labelings satisfy the first four
    # proposals, whose union still has mass one.
    _close(result[PARENTS][0], [0, 0, 0, 1, 0, 0, 1, 1, 1, 1, 0])
    _close(result[siblings][0], [0, 0, 1, 0, 0, 0, 1, 1, 1])


@pytest.mark.parametrize("listed", [False, True])
def test_half_siblings_and_private_missing_fathers(listed):
    people = [Person("M1", Sex.FEMALE)]
    for n in (1, 2):
        father = f"F{n}" if listed else None
        if listed:
            people.append(Person(father, Sex.MALE))
        people.append(Person(f"C{n}", Sex.FEMALE, "M1", father))
    data = {"C1": "CC AG C.", "C2": ".. G. AA"}
    queries = {("C1", "C2"): [(0, "has0"), ("has1", "has0"), (0, 0)]}
    result, _ = _check(Pedigree(people), data, cm=[0, 5, 8], queries=queries)
    # Given AA at site three, C1 retains C with chance 1/4 if the maternal
    # copy is shared, 1/2 otherwise. Thus sharing has posterior 1/3. The AG
    # call at site two is equally likely for either maternal allele. Back at
    # site one, a single flip changes sharing and only the mother can pass
    # the same C to C2. The independent paternal copy remains fair.
    r = (1 - exp(-2 * 0.08)) / 2
    q = (1 + 2 * r * (1 - r)) / 3
    _close(result["C2"][0], [(1 + q) / 4, 1 / 2, (1 - q) / 4, 0, 0, 0, q, 0])


def test_three_generations_from_original_calls_only():
    pedigree = Pedigree(
        [
            Person("G1", Sex.FEMALE),
            Person("G2", Sex.MALE),
            Person("M1", Sex.FEMALE, "G1", "G2"),
            Person("F1", Sex.MALE),
            Person("C1", Sex.FEMALE, "M1", "F1"),
        ]
    )
    grandparents = ("G1", "G2")
    queries = {grandparents: [("has0", None), ("has0", "has0"), (0, 0)]}
    data = {"C1": "CC AT AA", "G1": ".. TT A."}
    result, _ = _check(pedigree, data, queries=queries, cm=[0, 0, 7])
    # Only one grandparent can have passed the C through M1. Regardless of
    # which one it was, M1's other copy at the first site is a fair draw.
    _close(result["M1"][0], [0.5, 0.5, 0, 0, 0, 0, 1, 0])
    _close(result[grandparents][0, 6:], [1, 0, 0])
    # At site three G1 transmits A with chance 3/4 given A/., versus 1/2
    # for G2. Thus maternal descent from G1 has probability 3/5. With a fair
    # paternal allele, AT at site two adds no information about descent.
    r = (1 - exp(-2 * 0.07)) / 2
    q = (3 * (1 - r) + 2 * r) / 5
    _close(result["G1"][0], [(1 + q) / 4, 1 / 2, (1 - q) / 4, 0, 0, 0, q, 0])


def test_two_paths_to_the_same_founder_copy():
    pedigree = Pedigree(
        [
            Person("G1", Sex.FEMALE),
            Person("G2", Sex.MALE),
            Person("M1", Sex.FEMALE, "G1", "G2"),
            Person("F1", Sex.MALE, "G1", "G2"),
            Person("C1", Sex.MALE, "M1", "F1"),
        ]
    )
    queries = {PARENTS: [("has0", "has0"), (None, "has0"), (None, 0)]}
    result, _ = _check(pedigree, {"C1": "C."}, queries=queries)
    # Same grandparent (1/2) and same copy (1/2) give IBD 1/4. A retained C
    # supports both copies then. Otherwise the second copy is fair.
    _close(result["C1"][0], [5 / 8, 3 / 8, 0, 1 / 4, 0, 0, 1, 0])


def _first_cousins():
    return Pedigree(
        [
            Person("GG1", Sex.FEMALE),
            Person("GG2", Sex.MALE),
            Person("G1", Sex.FEMALE, "GG1", "GG2"),
            Person("G2", Sex.MALE, "GG1", "GG2"),
            Person("G3", Sex.MALE),
            Person("G4", Sex.FEMALE),
            Person("M1", Sex.FEMALE, "G1", "G3"),
            Person("F1", Sex.MALE, "G4", "G2"),
            Person("C1", Sex.FEMALE, "M1", "F1"),
        ]
    )


def test_linked_first_cousins_against_all_absolute_states():
    # A homozygous child favors shared descent. At the next site a retained
    # A conflicts with descent from GG1's observed GG along that path.
    data = {"C1": "CC A.", "GG1": "CT GG"}
    facts = [("has0", "has0"), ("has0", "has1"), (0, "has1"), (None, 1)]
    _check(_first_cousins(), data, cm=[0, 6.5], error=0.025, queries={PARENTS: facts})


def test_first_cousins_one_retained_copy_can_support_both():
    pedigree = _first_cousins()
    (block,) = _single_marker(pedigree, call_block(Loci("1", [1]), ["C."]))
    np.testing.assert_array_equal(block.classes, [[1, -1]])
    np.testing.assert_array_equal(block.modeled, [True])
    # Each path must choose the related grandparent, then both choose the
    # same great-grandparent and the same copy. P(IBD) = (1/2)^4. Retaining C
    # has likelihood 1/2 either way. Only the IBD event supports both copies.
    child = block.people.index("C1")
    _close(block.genotype[child, 0], [17 / 32, 15 / 32, 0])
    _close(block.supported_genotype[child, 0], [1 / 16, 0, 0])
    _close(block.supported_allele[child, 0], [1, 0])
    # q is the chance the retained identity occurs in an ancestor. Each direct
    # grandparent has 1/4, plus 1/4 * 1/2 via a full sibling for G1 and G2.
    # A parent gets 1/2 directly, plus 1/2 * 1/2 * 1/2 * 1/2 via the cousin.
    # Each shared great-grandparent has two disjoint paths of mass 1/8.
    for name, q in [
        ("M1", 9 / 16),
        ("F1", 9 / 16),
        ("G1", 3 / 8),
        ("G2", 3 / 8),
        ("G3", 1 / 4),
        ("G4", 1 / 4),
        ("GG1", 1 / 4),
        ("GG2", 1 / 4),
    ]:
        i = block.people.index(name)
        _close(block.genotype[i, 0], [(1 + q) / 4, 1 / 2, (1 - q) / 4])
        _close(block.supported_genotype[i, 0], [0, 0, 0])
        _close(block.supported_allele[i, 0], [q, 0])


def test_distance_across_missing_and_multiallelic_sites_and_independent_forcing():
    pedigree, _ = nuclear(2)
    data = {"M1": ".. .. AA .. ..", "C1": "AA .. AG .. CC", "C2": "GG .. AC .. CC"}
    result, calls = _check(
        pedigree,
        data,
        cm=[0, 0, 6, 14, 17],
        queries={PARENTS: [(0, 0), (None, "has0")]},
    )
    # The siblings received different homologs at the first site. At the last
    # site they receive the same one if exactly one transmission flipped.
    # Seeing C twice has likelihood 1/2 if same and 1/4 if different. Only
    # different homologs support CC, while same leaves one fair homolog.
    r = (1 - exp(-2 * 0.17)) / 2
    same = 2 * r * (1 - r)
    _close(
        result["F1"][4],
        [1 / (1 + same), same / (1 + same), 0, (1 - same) / (1 + same), 0, 0, 1, 0],
    )
    assert calls["F1"][2].tolist() == [call_mask(".."), 0, 0]
    assert calls["C1"][2].tolist() == [call_mask("AG"), 1, 0]
    # At the skipped site the AA mother forces both non-A alleles to come
    # from the father. His unordered forced domain is exactly CG.
    unit = _family(pedigree, tuple(data))
    loci = Loci("1", np.arange(1, 6))
    evidence = {p: call_block(loci, row.split()) for p, row in data.items()}
    forced = project_forced(unit, evidence, loci, max_bytes=BUDGET)
    father = next(i for i, p in enumerate(unit.people) if unit.original[p] == "F1")
    assert forced.allowed[father, 2] == call_mask("CG")


def test_linked_replay_and_relabeling():
    pedigree, _ = nuclear(3)
    data = {
        "M1": "AG AA .. GG AG .. AA GG AA AG .. AG GG .. AA AG GG",
        "C1": "AA AG A. GG AG .. AA AG AG GG AA AG AG GG AG AA GG",
        "C2": "AG AA GG AG A. .. AG GG AA AG AG AA GG AG AA AG AG",
        "C3": "GG AG AG GG GG .. A. AG AG AG GG GG AG AA AG GG AG",
    }
    cm = [0, 0, 0.1, 1, 1.5, 4, 7, 7.1, 8, 9, 9, 10, 10.5, 11, 20, 21, 27]
    expected, _ = _check(pedigree, data, cm=cm, error=0.025)
    # Reverse input order, rename the siblings, mirror parent roles and swap
    # A/G. Every latent outcome has a counterpart with the same weight, with
    # the two dosage extremes and the corresponding allele labels exchanged.
    rename = {"M1": "F1", "F1": "M1", "C1": "C3", "C2": "C1", "C3": "C2"}
    mirrored = Pedigree(
        [
            Person("C1", Sex.MALE, "M1", "F1"),
            Person("C3", Sex.FEMALE, "M1", "F1"),
            Person("C2", Sex.FEMALE, "M1", "F1"),
            Person("F1", Sex.MALE),
            Person("M1", Sex.FEMALE),
        ]
    )
    swapped = {
        rename[name]: row.translate(str.maketrans("AG", "GA"))
        for name, row in reversed(data.items())
    }
    actual, _ = _check(mirrored, swapped, cm=cm, error=0.025)
    for name, values in expected.items():
        _close(actual[rename[name]], values[:, [2, 1, 0, 5, 4, 3, 7, 6]])


def test_all_uncalled_and_no_chromosome_block_are_equivalent():
    pedigree, names = nuclear(1)
    # No observed bases give no modeled rows. Missing blocks supply no factor.
    for row in (".. .. ..", None):
        _, calls = _check(
            pedigree,
            dict.fromkeys(names, row),
            cm=[0, 1, 20],
            queries={PARENTS: [(None, "has0")]},
        )
        for person in calls.values():
            assert person.tolist() == [[call_mask(".."), 0, 0]] * 3


def test_project_calls_requires_the_original_observations_including_no_calls():
    pedigree, tested = nuclear(2)
    unit = _family(pedigree, tested)
    loci = Loci("1", [1])
    evidence = {"C1": call_block(loci, ["AG"]), "C2": call_block(loci, [".."])}
    (block,) = infer_unit(
        unit, pedigree, evidence, np.zeros(1), call_error=0.01, max_bytes=BUDGET
    )
    # M1 was tested but supplied no block. C2 supplied a block with no call.
    # Asserted order leaves the observed genotype unchanged.
    reordered = {**evidence, "C1": call_block(loci, ["G|A"])}
    calls = project_calls(block, reordered, call_threshold=0.99)
    assert calls.allowed[block.people.index("C1"), 0] == call_mask("AG")
    other = Loci("1", [2])
    for changed in [
        {"C1": evidence["C1"]},
        {"C2": evidence["C2"]},
        {**evidence, "M1": evidence["C2"]},
        {"C1": call_block(other, ["AG"]), "C2": call_block(other, [".."])},
        {**evidence, "C1": call_block(loci, ["AA"])},
        {**evidence, "C1": _Calls(loci, [call_mask("AG")], [-1], [[2, 0, 0]])},
    ]:
        with pytest.raises(ValueError):
            project_calls(block, changed, call_threshold=0.99)


@pytest.mark.parametrize("kind", [2, 3])
def test_reject_reconstructed_input(kind):
    pedigree = Pedigree([Person("C1", Sex.FEMALE)])
    loci = Loci("1", [1])
    # An inferred genotype or a marked block is never another observation.
    for calls, exception in [
        (_Calls(loci, [call_mask("AG")], [-1], [[kind, 0, 0]]), ValueError),
        (_Calls(loci, [call_mask("A|G")], [7], [[1, kind, 0]]), ValueError),
        (_DerivedCalls(loci, [call_mask("AG")], [-1], [[1, 0, 0]]), TypeError),
    ]:
        with pytest.raises(exception):
            list(_single_marker(pedigree, calls))


def test_partial_child_completes_from_its_two_observed_parents():
    pedigree, _ = nuclear(1)
    data = {"M1": "AA", "F1": "GG", "C1": "A."}
    result, calls = _check(pedigree, data)
    # Every possible maternal transmission is A and every paternal one is G.
    # The parental observations support both even though C1 retained only A.
    _close(result["C1"][0], [0, 1, 0, 0, 1, 0, 1, 1])
    assert calls["C1"][0].tolist() == [call_mask("AG"), 3, 0]


def test_supported_threshold_warnings_and_partial_completion_at_block_offset():
    raw = call_block(
        Loci("1", np.arange(1, 9)), ["GG", "..", "..", "AG", "A.", "A.", "AA", ".."]
    )
    # Index zero in the raw evidence is outside this block. Threshold 7/8
    # and its complement are exactly representable, including both boundaries.
    # Columns are dosage, fully supported dosage, supported allele.
    masses = np.array(
        [
            [0.999, 0.001, 0, 0, 0, 0, 0.999, 0],
            [0.05, 0.9, 0.05, 0, 0.85, 0, 0.90, 0.90],
            [0.95, 0.05, 0, 0.95, 0, 0, 0.95, 0],
            [0, 0.05, 0.95, 0, 0, 0.95, 0, 0.95],
            [0.125, 0.875, 0, 0, 0.875, 0, 1, 0.875],
            [0.125, 0.875, 0, 0, 0.875, 0, 0.875, 0.875],
            [0, 0.125, 0.875, 0, 0, 0.875, 0, 0.875],
        ]
    )
    block = PosteriorBlock(
        start=1,
        people=("C1",),
        classes=np.array([[0, 2]] * 7, dtype=np.int8),
        genotype=masses[None, :, :3],
        modeled=np.ones(7, dtype=bool),
        supported_genotype=masses[None, :, 3:6],
        supported_allele=masses[None, :, 6:],
        couples={},
    )
    calls = project_calls(block, {"C1": raw}, call_threshold=0.875)
    # One supported A despite near-certain AA. Tied allele support abstains.
    # Neither warning replaces raw evidence. The compatible partial completes
    # at equality, whereas an observed AA at 1/8 does not trigger a warning.
    expected = ["A.", "..", "AG", "A.", "AG", "AA", "GG"]
    np.testing.assert_array_equal(calls.allowed, [[call_mask(c) for c in expected]])
    np.testing.assert_array_equal(calls.kinds, [[3, 0, 1, 1, 3, 1, 3]])
    np.testing.assert_array_equal(calls.likely_error, [[0, 0, 1, 1, 0, 0, 0]])
    assert raw.allowed[5] == call_mask("A.")
    assert raw.kinds[5, 0] == 1
