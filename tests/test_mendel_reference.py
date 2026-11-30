from itertools import combinations_with_replacement, product

import numpy as np
import pytest

from lineage.reconstruction.encoding import _Calls, align
from lineage.reconstruction.mendel import transmit
from lineage.types import Loci, Sex

BASES = "ACGT"
MISSING, OBSERVED, FORCED, ASSERTED = 0, 1, 2, 4
UNLINKED = -1
DIPLOID = frozenset(a + b for a, b in product(BASES, repeat=2))
HAPLOID = frozenset(base + "-" for base in BASES)
PARTIAL_A = frozenset(pair for pair in DIPLOID if "A" in pair)
PARTIAL_C = frozenset(pair for pair in DIPLOID if "C" in pair)


def _unordered(alleles):
    return frozenset((alleles, alleles[::-1]))


def _encode(domain):
    return sum(1 << (5 * BASES.index(a) + "ACGT-".index(b)) for a, b in domain)


def _allele_mask(alleles):
    return sum(1 << BASES.index(base) for base in set(alleles))


def _calls(loci, domains, *, phase_sets=None):
    if phase_sets is None:
        phase_sets = [UNLINKED] * len(domains)
    kinds = [
        (
            MISSING if domain in (DIPLOID, HAPLOID) else OBSERVED,
            MISSING if phase_set == UNLINKED else ASSERTED,
            MISSING,
        )
        for domain, phase_set in zip(domains, phase_sets, strict=True)
    ]
    return _Calls(
        loci,
        np.array([_encode(domain) for domain in domains], dtype=np.uint32),
        np.array(phase_sets, dtype=np.int64),
        np.array(kinds, dtype=np.uint8),
    )


def _check(
    result, loci, domains, mothers, fathers, kinds, *, contradictions=(), conflicts=()
):
    assert result.child.loci is loci
    np.testing.assert_array_equal(
        result.child.allowed, [_encode(domain) for domain in domains]
    )
    np.testing.assert_array_equal(
        result.from_mother, [_allele_mask(alleles) for alleles in mothers]
    )
    np.testing.assert_array_equal(
        result.from_father, [_allele_mask(alleles) for alleles in fathers]
    )
    np.testing.assert_array_equal(result.child.kinds, kinds)
    np.testing.assert_array_equal(
        result.contradiction, [i in contradictions for i in range(len(domains))]
    )
    np.testing.assert_array_equal(
        result.phase_conflict, [i in conflicts for i in range(len(domains))]
    )
    expected_phase = np.asarray(kinds)[:, 1]
    np.testing.assert_array_equal(
        result.child.phase_set == UNLINKED, expected_phase == MISSING
    )
    forced_sets = set(result.child.phase_set[expected_phase == FORCED])
    asserted_sets = set(result.child.phase_set[expected_phase == ASSERTED])
    assert len(forced_sets) == int(np.any(expected_phase == FORCED))
    assert forced_sets.isdisjoint(asserted_sets)
    for mask in (result.from_mother, result.from_father):
        assert mask.dtype == np.uint8
        assert not mask.flags.writeable
    for flag in (result.contradiction, result.phase_conflict):
        assert flag.dtype == np.bool_
        assert not flag.flags.writeable


@pytest.mark.parametrize(
    "mother,father,child", tuple(product(("AA", "AG", "GG", None), repeat=3))
)
def test_transmission_matches_concrete_parent_allele_choices(mother, father, child):
    locus = Loci("1", [271_913])
    genotypes = tuple("".join(pair) for pair in combinations_with_replacement(BASES, 2))
    maternal_genotypes = genotypes if mother is None else (mother,)
    paternal_genotypes = genotypes if father is None else (father,)

    # Deal one physical copy from each concrete parental genotype, then compare the child call.
    deals = {
        a + b
        for maternal_genotype, paternal_genotype in product(
            maternal_genotypes, paternal_genotypes
        )
        for a, b in product(maternal_genotype, paternal_genotype)
        if child is None or "".join(sorted(a + b)) == child
    }
    child_domain = DIPLOID if child is None else _unordered(child)
    result = transmit(
        _calls(locus, [child_domain]),
        _calls(locus, [DIPLOID if mother is None else _unordered(mother)]),
        _calls(locus, [DIPLOID if father is None else _unordered(father)]),
        child_sex=None,
        region="autosome",
    )
    if not deals:
        _check(
            result,
            locus,
            [child_domain],
            [""],
            [""],
            [(OBSERVED, MISSING, MISSING)],
            contradictions=(0,),
        )
        return

    maternal_alleles, paternal_alleles = (
        set(alleles) for alleles in zip(*deals, strict=True)
    )
    if child is not None:
        genotype_kind = OBSERVED
    else:
        possible_genotypes = {"".join(sorted(deal)) for deal in deals}
        genotype_kind = MISSING if possible_genotypes == set(genotypes) else FORCED
    phase_and_origin = (
        FORCED if 1 in (len(maternal_alleles), len(paternal_alleles)) else MISSING
    )
    _check(
        result,
        locus,
        [deals],
        [maternal_alleles],
        [paternal_alleles],
        [(genotype_kind, phase_and_origin, phase_and_origin)],
    )


def test_homozygous_parent_resolves_order_and_rejects_an_allele_neither_parent_has():
    loci = Loci("1", [496_213, 496_385, 496_541, 496_682, 496_917, 497_038, 497_102])
    child = _calls(
        loci,
        [
            _unordered("AG"),
            _unordered("AG"),
            {"AA"},
            _unordered("AG"),
            DIPLOID,
            _unordered("GT"),
            _unordered("CG"),
        ],
    )
    mother = _calls(
        loci,
        [{"AA"}, _unordered("AG"), {"AA"}, _unordered("AC"), {"AA"}, {"TT"}, {"AC"}],
        phase_sets=[UNLINKED] * 6 + [59],
    )
    father = _calls(
        loci,
        [
            _unordered("AG"),
            _unordered("AG"),
            _unordered("AG"),
            _unordered("AC"),
            {"AA"},
            _unordered("CG"),
            {"TG"},
        ],
        phase_sets=[UNLINKED] * 6 + [47],
    )

    # The A-only and T-only mothers fix their copies. Two AG parents can swap roles.
    # AC parents share A with the AG child, but neither can supply its G.
    # The final parents can each transmit the second copy of their asserted call.
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        loci,
        [{"AG"}, _unordered("AG"), {"AA"}, _unordered("AG"), {"AA"}, {"TG"}, {"CG"}],
        ["A", "AG", "A", "", "A", "T", "C"],
        ["G", "AG", "A", "", "A", "G", "G"],
        [
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, MISSING, MISSING),
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, MISSING, MISSING),
            (FORCED, FORCED, FORCED),
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, FORCED, FORCED),
        ],
        contradictions=(3,),
    )


@pytest.mark.parametrize("known_parent", ["mother", "father"])
def test_a_missing_parent_can_contribute_any_base(known_parent):
    loci = Loci("1", [816_314, 817_473, 819_631])
    child = _calls(loci, [_unordered("AG"), DIPLOID, {"AA"}])
    homozygous = _calls(loci, [{"AA"}] * 3)
    if known_parent == "mother":
        parents = homozygous, None
        domains = [{"AG"}, {"A" + base for base in BASES}, {"AA"}]
        mothers, fathers = ["A", "A", "A"], ["G", BASES, "A"]
    else:
        parents = None, homozygous
        domains = [{"GA"}, {base + "A" for base in BASES}, {"AA"}]
        mothers, fathers = ["G", BASES, "A"], ["A", "A", "A"]

    # A is fixed on the known parent's copy. An AA child also fixes the absent role's copy.
    _check(
        transmit(child, *parents, child_sex=None, region="autosome"),
        loci,
        domains,
        mothers,
        fathers,
        [
            (OBSERVED, FORCED, FORCED),
            (FORCED, FORCED, FORCED),
            (OBSERVED, FORCED, FORCED),
        ],
    )


def test_partial_observation_keeps_its_kind_until_the_other_allele_is_determined():
    loci = Loci("1", [921_313, 921_440, 921_721, 921_854])
    child = _calls(loci, [PARTIAL_A, PARTIAL_A, PARTIAL_A, DIPLOID])
    mother = _calls(loci, [{"AA"}, {"AA"}, {"AA"}, DIPLOID])
    father = _calls(loci, [DIPLOID, {"TT"}, {"AA"}, DIPLOID])

    # The first row still guarantees one A. The next two gain a T or a second A.
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        loci,
        [{"A" + base for base in BASES}, {"AT"}, {"AA"}, DIPLOID],
        ["A", "A", "A", BASES],
        [BASES, "T", "A", BASES],
        [
            (OBSERVED, FORCED, FORCED),
            (FORCED, FORCED, FORCED),
            (FORCED, FORCED, FORCED),
            (MISSING, MISSING, MISSING),
        ],
    )
    _check(
        transmit(child, None, None, child_sex=None, region="autosome"),
        loci,
        [PARTIAL_A, PARTIAL_A, PARTIAL_A, DIPLOID],
        [BASES] * 4,
        [BASES] * 4,
        [(OBSERVED, MISSING, MISSING)] * 3 + [(MISSING, MISSING, MISSING)],
    )


def test_parent_used_in_two_trios_retains_the_original_partial_observation():
    locus = Loci("1", [1_946_233])
    mother = _calls(locus, [PARTIAL_C])
    original = mother.allowed.copy()
    maternal_grandmother = _calls(locus, [{"CC"}])
    maternal_grandfather = _calls(locus, [{"GG"}])
    child = _calls(locus, [_unordered("CT")])
    father = _calls(locus, [{"CC"}])

    # The ancestors force C|G for their child. Her original partial C allows a T for her own child.
    _check(
        transmit(
            mother,
            maternal_grandmother,
            maternal_grandfather,
            child_sex=None,
            region="autosome",
        ),
        locus,
        [{"CG"}],
        ["C"],
        ["G"],
        [(FORCED, FORCED, FORCED)],
    )
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        locus,
        [{"TC"}],
        ["T"],
        ["C"],
        [(OBSERVED, FORCED, FORCED)],
    )
    np.testing.assert_array_equal(mother.allowed, original)


def test_daughter_receives_one_x_allele_from_each_parent():
    loci = Loci("X", [3_014_281, 3_018_765, 3_029_760, 3_037_041])
    child = _calls(loci, [_unordered("AG"), _unordered("CG"), DIPLOID, DIPLOID])
    mother = _calls(loci, [_unordered("AC"), {"AA"}, {"CC"}, DIPLOID])
    father = _calls(loci, [{"G-"}, {"G-"}, {"T-"}, {"G-"}])

    # The father's X fixes the second copy when a maternal allele fits the child's call.
    _check(
        transmit(child, mother, father, child_sex=Sex.FEMALE, region="x"),
        loci,
        [{"AG"}, _unordered("CG"), {"CT"}, {base + "G" for base in BASES}],
        ["A", "", "C", BASES],
        ["G", "", "T", "G"],
        [
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, MISSING, MISSING),
            (FORCED, FORCED, FORCED),
            (FORCED, FORCED, FORCED),
        ],
        contradictions=(1,),
    )


def test_son_receives_only_a_maternal_x_allele():
    loci = Loci("X", [3_104_281, 3_118_765, 3_129_760, 3_137_041, 3_155_032])
    child = _calls(loci, [{"A-"}, {"T-"}, HAPLOID, HAPLOID, HAPLOID])
    mother = _calls(loci, [_unordered("AG"), {"CC"}, DIPLOID, {"GG"}, _unordered("CG")])
    father = _calls(Loci("1", [1_825_493]), [{"TT"}])

    # The father is ignored even on an unrelated axis. Maternal CG narrows the call to two options.
    _check(
        transmit(child, mother, father, child_sex=Sex.MALE, region="x"),
        loci,
        [{"A-"}, {"T-"}, HAPLOID, {"G-"}, {"C-", "G-"}],
        ["A", "", BASES, "G", "CG"],
        [""] * 5,
        [
            (OBSERVED, MISSING, FORCED),
            (OBSERVED, MISSING, MISSING),
            (MISSING, MISSING, MISSING),
            (FORCED, MISSING, FORCED),
            (FORCED, MISSING, MISSING),
        ],
        contradictions=(1,),
    )
    _check(
        transmit(child, None, None, child_sex=Sex.MALE, region="x"),
        loci,
        [{"A-"}, {"T-"}, HAPLOID, HAPLOID, HAPLOID],
        ["A", "T", BASES, BASES, BASES],
        [""] * 5,
        [
            (OBSERVED, MISSING, FORCED),
            (OBSERVED, MISSING, FORCED),
            (MISSING, MISSING, MISSING),
            (MISSING, MISSING, MISSING),
            (MISSING, MISSING, MISSING),
        ],
    )


@pytest.mark.parametrize("first,second", [("AG", "CT"), ("GA", "TC")])
def test_a_compatible_whole_set_preserves_the_residual_assertion(first, second):
    loci = Loci("1", [1_718_505, 1_718_724, 1_718_943, 1_719_021, 1_719_349, 1_719_666])
    child = _calls(
        loci, [{first}, {second}, {"TG"}, {"CA"}, {"CC"}, {"TA"}], phase_sets=[17] * 6
    )
    mother = _calls(
        loci, [{"AA"}, {"CC"}, _unordered("GT"), _unordered("AC"), {"CC"}, {"GG"}]
    )
    father = _calls(
        loci, [{"GG"}, {"TT"}, _unordered("GT"), _unordered("AC"), {"CC"}, {"CC"}]
    )

    # Both forced heterozygotes agree directly or after one common swap. CC agrees either
    # way, and the impossible TA transmission supplies no constraint on this phase set.
    result = transmit(child, mother, father, child_sex=None, region="autosome")
    _check(
        result,
        loci,
        [{"AG"}, {"CT"}, {"TG"}, {"CA"}, {"CC"}, {"TA"}],
        ["A", "C", "GT", "AC", "C", ""],
        ["G", "T", "GT", "AC", "C", ""],
        [
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, ASSERTED, MISSING),
            (OBSERVED, ASSERTED, MISSING),
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, ASSERTED, MISSING),
        ],
        contradictions=(5,),
    )
    assert len(set(result.child.phase_set[[2, 3, 5]])) == 1


def test_mixed_alignment_conflicts_with_one_asserted_phase_set_without_mutating_inputs():
    loci = Loci("1", [2_083_174, 2_124_617, 2_148_903, 2_153_926])
    child = _calls(loci, [{"AG"}, {"TC"}, {"TG"}, {"CA"}], phase_sets=[23, 23, 23, 29])
    mother = _calls(loci, [{"AA"}, {"CC"}, _unordered("GT"), _unordered("AC")])
    father = _calls(loci, [{"GG"}, {"TT"}, _unordered("GT"), _unordered("AC")])
    arrays = [loci.pos] + [
        array
        for calls in (child, mother, father)
        for array in (calls.allowed, calls.phase_set, calls.kinds)
    ]
    snapshots = [(array.copy(), array.flags.writeable) for array in arrays]

    # AG agrees as entered, but TC needs a swap. The linked TG loses its assertion.
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        loci,
        [{"AG"}, {"CT"}, _unordered("GT"), {"CA"}],
        ["A", "C", "GT", "AC"],
        ["G", "T", "GT", "AC"],
        [
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, FORCED, FORCED),
            (OBSERVED, MISSING, MISSING),
            (OBSERVED, ASSERTED, MISSING),
        ],
        conflicts=(0, 1, 2),
    )
    for array, (snapshot, was_writeable) in zip(arrays, snapshots, strict=True):
        np.testing.assert_array_equal(array, snapshot)
        assert array.flags.writeable == was_writeable


def test_transmission_rejects_a_misaligned_parent_axis():
    child = _calls(Loci("1", [1_327_492]), [{"AA"}])
    father = _calls(Loci("1", [1_327_493]), [{"AA"}])
    with pytest.raises(ValueError):
        transmit(child, None, father, child_sex=None, region="autosome")


@pytest.mark.parametrize(
    "chrom,region,sex,child_domain,mother_domain,father_domain",
    [
        ("1", "invalid", None, {"AA"}, {"AA"}, {"AA"}),
        ("X", "x", None, {"AA"}, {"AA"}, {"A-"}),
        ("X", "x", Sex.MALE, {"AA"}, {"AA"}, {"A-"}),
        ("X", "x", Sex.FEMALE, {"A-"}, {"AA"}, {"A-"}),
        ("X", "x", Sex.FEMALE, {"AA"}, {"AA"}, {"AA"}),
        ("X", "x", Sex.FEMALE, {"AA"}, {"A-"}, {"A-"}),
    ],
)
def test_transmission_rejects_invalid_region_sex_and_ploidy(
    chrom,
    region,
    sex,
    child_domain,
    mother_domain,
    father_domain,
):
    locus = Loci(chrom, [3_421_811])
    child = _calls(locus, [child_domain])
    mother = _calls(locus, [mother_domain])
    father = _calls(locus, [father_domain])
    with pytest.raises(ValueError):
        transmit(child, mother, father, child_sex=sex, region=region)


def test_a_single_orientation_per_genotype_does_not_restrict_an_unphased_call():
    locus = Loci("1", [7_481_053])
    one_orientation = {a + b for a, b in combinations_with_replacement(BASES, 2)}
    child = _calls(locus, [one_orientation])

    # Each unordered genotype is available, and neither parent limits its orientation.
    _check(
        transmit(child, None, None, child_sex=None, region="autosome"),
        locus,
        [DIPLOID],
        [BASES],
        [BASES],
        [(MISSING, MISSING, MISSING)],
    )


def test_transmission_rejects_inference_with_observed_and_missing_kinds():
    locus = Loci("1", [8_142_565])
    mother = _calls(locus, [PARTIAL_A])
    maternal_grandmother = _calls(locus, [_unordered("AG")])
    maternal_grandfather = _calls(locus, [_unordered("AC")])
    child = _calls(locus, [_unordered("AT")])
    father = _calls(locus, [{"AA"}])

    # Of the grandparents' four ordered pairs, only GC lacks A. A remains the
    # sole guaranteed allele, and both parental projections have two options.
    earlier = transmit(
        mother,
        maternal_grandmother,
        maternal_grandfather,
        child_sex=None,
        region="autosome",
    )
    _check(
        earlier,
        locus,
        [{"AA", "AC", "GA"}],
        ["AG"],
        ["AC"],
        [(OBSERVED, MISSING, MISSING)],
    )

    # The original partial call can supply T, and the father can only supply A.
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        locus,
        [{"TA"}],
        ["T"],
        ["A"],
        [(OBSERVED, FORCED, FORCED)],
    )
    with pytest.raises(ValueError):
        transmit(child, earlier.child, father, child_sex=None, region="autosome")

    # The extra paternal locus makes alignment extend the axis of both maternal blocks.
    extended_father = _calls(Loci("1", [8_142_565, 8_143_091]), [{"AA"}, DIPLOID])
    aligned = align(
        {
            "child": {"1": child},
            "mother": {"1": mother},
            "inferred_mother": {"1": earlier.child},
            "father": {"1": extended_father},
        },
        sexes={
            "child": None,
            "mother": Sex.FEMALE,
            "inferred_mother": Sex.FEMALE,
            "father": Sex.MALE,
        },
    )
    child, mother, inferred_mother, father = (
        aligned[name]["1"] for name in ("child", "mother", "inferred_mother", "father")
    )
    assert child.loci is mother.loci is inferred_mother.loci is father.loci
    _check(
        transmit(child, mother, father, child_sex=None, region="autosome"),
        child.loci,
        [{"TA"}, DIPLOID],
        ["T", BASES],
        ["A", BASES],
        [(OBSERVED, FORCED, FORCED), (MISSING, MISSING, MISSING)],
    )
    with pytest.raises(ValueError):
        transmit(child, inferred_mother, father, child_sex=None, region="autosome")
