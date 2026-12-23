from __future__ import annotations

from itertools import product

import pandas as pd
import pytest

from lineage import Lineage


@pytest.fixture
def family(tmp_path, monkeypatch):
    ln = Lineage(output_dir=str(tmp_path), resources_dir=str(tmp_path))
    sexes = {"C1": "Female", "C2": "Male", "M1": "Female", "F1": "Male"}
    people = {name: ln.create_individual(name) for name in sexes}
    monkeypatch.setattr(
        type(people["C1"]), "sex", property(lambda ind: sexes[ind.name])
    )

    def sample(name, calls, *, chrom="1", positions=None, ids=None):
        if positions is None:
            positions = range(1, len(calls) + 1)
        if ids is None:
            ids = [f"rs{pos}" for pos in positions]
        ind = people[name]
        ind._build = 37
        ind._snps = pd.DataFrame(
            {"chrom": chrom, "pos": positions, "genotype": calls},
            index=pd.Index(ids, name="rsid"),
        )
        return ind

    return ln.find_discordant_snps, sample, sexes


def test_shared_allele_is_insufficient_in_either_parent_order(family):
    find, sample, _ = family
    child = sample("C1", ["GA", "AG", "AG", "AA", None, "GG"])
    mother = sample("M1", ["CA", "AA", "AG", "AA", "AA", "AA"])
    father = sample("F1", ["AC", "AG", "AG", "AG", "AA", None])

    # At 1 neither AC can give G. At 2–4 A+G, A+G and A+A work.
    # At 5 the child could be AA. At 6 even an unknown father cannot
    # compensate for the mother's obligatory A.
    for first, second in [(mother, father), (father, mother)]:
        result = find(child, first, second)
        assert result.index.name == "rsid"
        assert result.index.tolist() == ["rs1", "rs6"]
        assert result.columns.tolist() == [
            "chrom",
            "pos",
            "genotype_C1",
            f"genotype_{first.name}",
            f"genotype_{second.name}",
        ]
        assert result.loc["rs1"].tolist() == ["1", 1, "AG", "AC", "AC"]
        assert result.at["rs6", "genotype_M1"] == "AA"
        assert pd.isna(result.at["rs6", "genotype_F1"])

    # At 1 either single AC can supply A if the absent parent supplies G.
    assert find(child, mother).index.tolist() == ["rs6"]
    assert find(child, father).empty


def test_aliases_and_reused_identifiers(family):
    find, sample, _ = family
    child = sample(
        "C1",
        ["CC", "TC", "CT", None, "AA"],
        chrom=["10", "2", "2", "2", "2"],
        positions=[100, 100, 100, 100, 200],
        ids=["rs8", "rs5", "rs2", "rs4", "rs9"],
    )
    mother = sample(
        "M1",
        ["AA", "GG", "AA"],
        chrom=["2", "2", "10"],
        positions=[100, 201, 100],
        ids=["rs1", "rs9", "rs8"],
    )

    # AA can give neither C nor T. The CT aliases describe one call,
    # and the two rs9 observations at 200 and 201 cannot be compared.
    result = find(child, mother)
    assert result.index.tolist() == ["rs1;rs2;rs4;rs5", "rs8"]
    assert result.to_numpy().tolist() == [
        ["2", 100, "CT", "AA"],
        ["10", 100, "CC", "AA"],
    ]


def test_son_receives_only_maternal_x(family):
    find, sample, _ = family
    son = sample("C2", ["AA", "G", "AG"], chrom="X")
    mother = sample("M1", ["CC", "AG", "TT"], chrom="X")
    father = sample("F1", ["A", "C", "C"], chrom="X")

    # X positions 1–3 precede PAR1. CC cannot give A, AG can give G,
    # and the son's two different bases at 3 leave him uncalled.
    assert find(son, father).empty
    for parents in [(mother,), (father, mother), (mother, father)]:
        result = find(son, *parents)
        assert result.index.tolist() == ["rs1"]
        assert result.at["rs1", "genotype_C2"] == "A"


def test_daughter_must_receive_fathers_x(family):
    find, sample, _ = family
    daughter = sample("C1", ["AG", "AG", "AG"], chrom="X")
    father = sample("F1", ["CC", "G", "CT"], chrom="X")

    # C is absent from AG, G is present, and CT is an uncalled male X.
    result = find(daughter, father)
    assert result.index.tolist() == ["rs1"]
    assert result.at["rs1", "genotype_F1"] == "C"


@pytest.mark.parametrize("override", [{"C2": ""}, {"M1": ""}, {"F1": "Female"}])
def test_unresolved_x_roles_preserve_autosomal_check(family, override):
    find, sample, sexes = family
    sexes.update(override)
    chrom = ["1", "X"]
    son = sample("C2", ["AA", "AA"], chrom=chrom)
    mother = sample("M1", ["CC", "CC"], chrom=chrom)
    father = sample("F1", ["CC", "CC"], chrom=chrom)

    # Neither CC supplies autosomal A. Unknown child sex, no identified
    # mother or two putative mothers each preclude the son's X check.
    assert find(son, mother, father).index.tolist() == ["rs1"]


@pytest.mark.parametrize("trio", [False, True])
def test_every_complete_autosomal_cross(family, trio):
    find, sample, _ = family
    calls = ("AA", "AC", "AG", "AT", "CC", "CG", "CT", "GG", "GT", "TT")
    cases = list(product(calls, calls, calls if trio else (None,)))
    children, mothers, fathers = zip(*cases, strict=True)
    parents = [sample("M1", mothers)]
    if trio:
        parents.append(sample("F1", fathers))

    # List all offspring of each cross. An absent parent can give any base.
    expected = []
    for pos, (child, mother, father) in enumerate(cases, start=1):
        offspring = {
            "".join(sorted((m, f))) for m in mother for f in (father or "ACGT")
        }
        if child not in offspring:
            expected.append(pos)

    result = find(sample("C1", children), *parents)
    assert result["pos"].tolist() == expected
