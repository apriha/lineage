"""Compare genotypes at matching SNP identifiers."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt
import pandas as pd

from lineage.shared_dna import _get_alleles, _is_strand_ambiguous, _no_shared_allele


def _find_discordant_snps(
    people: Sequence[tuple[str, pd.DataFrame]], *, exclude_strand_ambiguous: bool
) -> pd.DataFrame:
    """Find discordant SNPs by rsID for a pair or trio.

    Parameters
    ----------
    people : sequence of tuples
        Variable names and GRCh37 SNP tables indexed by rsID, with the reference
        first and one or two comparisons.
    exclude_strand_ambiguous : bool
        Exclude A/T and C/G SNPs, where a strand flip can be
        mistaken for a genotype difference.
    """
    name, reference = people[0]
    df = reference.loc[reference["genotype"].notnull()]
    columns = {"genotype": "genotype_" + name}
    for i, (name, snps) in enumerate(people[1:], start=2):
        column = f"genotype{i}"
        df = df.join(snps["genotype"].rename(column))
        columns[column] = "genotype_" + name

    df = df.rename(columns=columns)
    genotypes = list(columns.values())
    if exclude_strand_ambiguous:
        df = df.loc[~_is_strand_ambiguous(df, genotypes)]

    first = df[genotypes[0]]
    second = df[genotypes[1]]
    if len(genotypes) == 2:
        return df.loc[_is_discordant(first, second)]

    # Also flag a child who differs from two parents homozygous for the same allele.
    third = df[genotypes[2]]
    alleles2 = _get_alleles(second)
    trio_discordant: npt.NDArray[np.bool_] = (
        _is_discordant(first, second)
        | _is_discordant(first, third)
        | (
            (second.str.len() == 2).to_numpy()
            & (alleles2[:, 0] == alleles2[:, 1])
            & (second == third).to_numpy()
            & (first != second).to_numpy()
        )
    )
    return df.loc[trio_discordant]


def _is_discordant(
    genotypes1: pd.Series[str], genotypes2: pd.Series[str]
) -> npt.NDArray[np.bool_]:
    """Return True for unequal single alleles or diploid calls sharing no allele."""
    len1 = genotypes1.str.len().to_numpy()
    len2 = genotypes2.str.len().to_numpy()

    discordant: npt.NDArray[np.bool_] = (
        (len1 == 1) & (len2 == 1) & (genotypes1 != genotypes2).to_numpy()
    ) | (
        (len1 == 2)
        & (len2 == 2)
        & _no_shared_allele(_get_alleles(genotypes1), _get_alleles(genotypes2))
    )
    return discordant
