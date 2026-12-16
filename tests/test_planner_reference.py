"""Independent combined reports for named autosomal reconstruction."""

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from lineage.maps import GeneticMap
from lineage.reconstruction.pedigree import Pedigree, Person
from lineage.reconstruction.planner import reconstruct
from lineage.types import Loci, Sex
from tests.support.calls import call_block, call_mask
from tests.support.pedigrees import nuclear
from tests.test_family_constraints_reference import _oracle
from tests.test_inference_reference import _family, _first_cousins, _reference


def _run(pedigree, rows, threshold=0.99, diagnostics=None):
    # One cM per interval, including intervals next to all-missing markers.
    loci = Loci("1", 1 + 1_000_000 * np.arange(len(next(iter(rows.values())))))
    observations = {p: {"1": call_block(loci, row)} for p, row in rows.items()}
    result = reconstruct(
        pedigree,
        observations,
        GeneticMap.uniform(rate=1.0, chromosomes=("1",)),
        call_error=0,
        call_threshold=threshold,
    )
    assert set(result.calls) == set(pedigree.names)
    for blocks in result.calls.values():
        assert set(blocks) == {"1"}
        assert_array_equal(blocks["1"].loci.pos, loci.pos)
    positions = {}
    for diagnostic in result.diagnostics:
        assert diagnostic.chrom == "1"
        positions.setdefault(diagnostic.code, set()).update(diagnostic.positions)
    assert positions == (diagnostics or {})
    return {p: blocks["1"] for p, blocks in result.calls.items()}


def _check(block, genotypes, kinds):
    """Bars denote forced maternal-first order in one shared phase set."""
    assert_array_equal(block.allowed, [call_mask(g) for g in genotypes])
    ordered = np.array(["|" in g for g in genotypes])
    assert_array_equal(block.kinds, np.column_stack((kinds, 2 * ordered, 2 * ordered)))
    assert_array_equal(block.phase_set[~ordered], -1)
    if ordered.any():
        ids = block.phase_set[ordered]
        assert ids[0] >= 0
        assert_array_equal(ids, ids[0])


@pytest.mark.parametrize(
    "known,missing,child",
    [("M1", "F1", ["A|G", "C|T"]), ("F1", "M1", ["G|A", "T|C"])],
)
def test_one_transmitted_copy_in_either_parent(known, missing, child):
    pedigree, _ = nuclear(1)
    rows = {known: ["AA", "CC"], "C1": ["AG", "CT"]}
    calls = _run(pedigree, rows)
    # Subtract the homozygous parent's contribution. G then T reached C1,
    # but neither observation says anything about the untransmitted copy.
    _check(calls[known], rows[known], [1, 1])
    _check(calls[missing], ["G.", "T."], [2, 2])
    _check(calls["C1"], child, [1, 1])


def test_jointly_forced_father_at_three_base_sites():
    pedigree, _ = nuclear(2)
    rows = {"M1": ["AA", "TT"], "C1": ["AG", "CT"], "C2": ["AC", "AT"]}
    calls = _run(pedigree, rows, diagnostics={"multiallelic": {1, 1_000_001}})
    # The children require different paternal alleles at each skipped site.
    # Both are necessary, but the father's own parental order is unknown.
    _check(calls["F1"], ["CG", "AC"], [2, 2])
    _check(calls["M1"], rows["M1"], [1, 1])
    _check(calls["C1"], ["A|G", "T|C"], [1, 1])
    _check(calls["C2"], ["A|C", "T|A"], [1, 1])


def test_observed_and_newly_forced_child_genotypes_share_origin():
    pedigree, _ = nuclear(1)
    rows = {
        "M1": ["AA", "AG", "TT", "CC"],
        "F1": ["GG", "AG", "CC", "TT"],
        "C1": ["AG", "AG", "T.", ".."],
    }
    calls = _run(pedigree, rows)
    # Only the second site admits both orders. The first gains order alone,
    # the third gains one allele and the fourth gains both.
    _check(calls["C1"], ["A|G", "AG", "T|C", "C|T"], [1, 1, 2, 2])


def test_zero_likelihood_preserves_raw_and_independent_forced_calls():
    pedigree, _ = nuclear(2)
    rows = {
        "M1": ["AA", "AA", "CC"],
        "F1": ["AA", "..", ".."],
        "C1": ["AG", "AG", "CT"],
        "C2": ["..", "AA", "CT"],
    }
    calls = _run(pedigree, rows, 0.95, {"contradiction": {1}, "zero_likelihood": set()})
    # AA x AA cannot produce AG. Even C2 gets no forced AA there. Paternal
    # A and G at site two still follow, but no linked TT can survive at three.
    _check(calls["M1"], rows["M1"], [1, 1, 1])
    _check(calls["F1"], ["AA", "AG", "T."], [1, 2, 2])
    _check(calls["C1"], ["AG", "A|G", "C|T"], [1, 1, 1])
    assert calls["C2"].allowed[0] == call_mask("..")
    assert_array_equal(calls["C2"].kinds[0], [0, 0, 0])


def test_linked_completions_on_both_sides_of_a_distant_block():
    pedigree, _ = nuclear(2)
    rows = {p: [".."] * 17 for p in ("M1", "C1", "C2")}
    for site, genotypes in [
        (0, ("AA", "AG", "AG")),
        (6, ("AA", "AA", "AG")),
        (16, ("CC", "CT", "CT")),
    ]:
        for row, genotype in zip(rows.values(), genotypes, strict=True):
            row[site] = genotype
    unit = _family(pedigree, tuple(rows))
    _, posterior = _reference(unit, rows, np.arange(17), 0, {})
    # At index 6 paternal A and G came from distinct copies. Each end
    # requires only one base locally. If s is the chance of an odd flip
    # between the two transmissions, observing that base twice favors
    # sharing 2:1, so fully supported mass is (1-s)/(1+s) at each end.
    supported = posterior["F1"][:, 5]
    assert 0.70 < supported[16] < 0.80 < supported[0]
    for threshold in (0.70, 0.80):
        calls = _run(pedigree, rows, threshold)
        genotypes, kinds = [".."] * 17, [0] * 17
        genotypes[6], kinds[6] = "AG", 2
        for site, base in [(0, "G"), (16, "T")]:
            complete = supported[site] >= threshold
            genotypes[site] = base * 2 if complete else base + "."
            kinds[site] = 3 if complete else 2
        _check(calls["F1"], genotypes, kinds)


def test_half_siblings_only_complete_the_shared_parent_with_support():
    pedigree = Pedigree(
        [
            Person("M1", Sex.FEMALE),
            Person("F1", Sex.MALE),
            Person("F2", Sex.MALE),
            Person("C1", Sex.FEMALE, "M1", "F1"),
            Person("C2", Sex.MALE, "M1", "F2"),
        ]
    )
    rows = {
        "F1": ["AA", "TT"],
        "F2": ["GG", "TT"],
        "C1": ["AG", "CT"],
        "C2": ["AG", "CT"],
    }
    forced, contradictions, _ = _oracle(pedigree, rows, 2)
    assert not any(contradictions)
    _, posterior = _reference(_family(pedigree, tuple(rows)), rows, [0, 1], 0, {})
    # The two fathers require opposite maternal copies at site one, but
    # both children need C at site two. CC can also occur by chance on
    # an unseen copy, so its marginal exceeds its supported probability.
    mother = forced["person", "M1"]
    assert mother == [call_mask("AG"), call_mask("C.")]
    marginal, supported = posterior["M1"][1, [0, 3]]
    assert 0.95 < supported < 0.97 < marginal
    for threshold in (0.95, 0.97):
        calls = _run(pedigree, rows, threshold)
        complete = supported >= threshold
        _check(
            calls["M1"], ["AG", "CC" if complete else "C."], [2, 3 if complete else 2]
        )
        for father in ("F1", "F2"):
            _check(calls[father], rows[father], [1, 1])
        _check(calls["C1"], ["G|A", "C|T"], [1, 1])
        _check(calls["C2"], ["A|G", "C|T"], [1, 1])


def _repeated_ancestors():
    return Pedigree(
        [
            Person("G1", Sex.FEMALE),
            Person("G2", Sex.MALE),
            Person("M1", Sex.FEMALE, "G1", "G2"),
            Person("F1", Sex.MALE, "G1", "G2"),
            Person("C1", Sex.FEMALE, "M1", "F1"),
        ]
    )


@pytest.mark.parametrize(
    "family,ibd", [(_first_cousins, 1 / 16), (_repeated_ancestors, 1 / 4)]
)
def test_one_retained_allele_reaching_a_parent_by_two_paths(family, ibd):
    pedigree = family()
    rows = {"C1": ["C."]}
    _, posterior = _reference(_family(pedigree, ("C1",)), rows, [0], 0, {})
    # Either parent could have supplied C, so no ancestor is forced.
    # A parent carries the retained identity directly with chance 1/2.
    # Via the other parent the extra chance is 1/2 * 1/2 for siblings,
    # with two more choices of the related branch for first cousins.
    for name in ("M1", "F1"):
        assert posterior[name][0, 6] == pytest.approx(0.5 + ibd)
    # Only identical descent supports both copies from one retention.
    assert posterior["C1"][0, 3] == pytest.approx(ibd)
    for threshold in (0.55, 0.60):
        calls = _run(pedigree, rows, threshold)
        _check(calls["C1"], ["C."], [1])
        for name in pedigree.names:
            if name != "C1":
                supported = posterior[name][0, 6] >= threshold
                _check(
                    calls[name], ["C." if supported else ".."], [3 if supported else 0]
                )
