"""Results of lineage computations."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType
from typing import TypeAlias

import pandas as pd

__all__ = ["SharedDNA"]

_Parameter: TypeAlias = str | float | int | None | Sequence[str | tuple[str, int, int]]


@dataclass(frozen=True, slots=True, init=False, eq=False)
class SharedDNA:
    """Candidate shared DNA segments for the named individuals.

    ``callable_cm`` sums the genetic distances between consecutive autosomal
    positions with complete calls in everyone, after filtering. Intervals
    crossing an exclusion or exceeding either gap limit contribute nothing.
    Allele agreement and the segment thresholds do not affect this total.
    """

    individuals: tuple[str, ...]
    callable_cm: float
    _one_chrom: pd.DataFrame
    _two_chrom: pd.DataFrame
    _discrepant_snps: pd.DataFrame
    _one_chrom_rsids: pd.Index
    _two_chrom_rsids: pd.Index
    _parameters: Mapping[str, object]

    def __init__(
        self,
        *,
        individuals: tuple[str, ...],
        one_chrom: pd.DataFrame,
        two_chrom: pd.DataFrame,
        discrepant_snps: pd.DataFrame,
        one_chrom_rsids: pd.Index,
        two_chrom_rsids: pd.Index,
        callable_cm: float,
        parameters: Mapping[str, _Parameter],
    ) -> None:
        object.__setattr__(self, "individuals", tuple(individuals))
        object.__setattr__(self, "callable_cm", float(callable_cm))
        object.__setattr__(self, "_one_chrom", _copy_frame(one_chrom))
        object.__setattr__(self, "_two_chrom", _copy_frame(two_chrom))
        object.__setattr__(self, "_discrepant_snps", _copy_frame(discrepant_snps))
        object.__setattr__(self, "_one_chrom_rsids", _copy_index(one_chrom_rsids))
        object.__setattr__(self, "_two_chrom_rsids", _copy_index(two_chrom_rsids))
        settings = {
            name: tuple(value)
            if isinstance(value, Sequence) and not isinstance(value, str)
            else value
            for name, value in parameters.items()
        }
        object.__setattr__(self, "_parameters", MappingProxyType(settings))

    @property
    def one_chrom(self) -> pd.DataFrame:
        """Return segments compatible with sharing at least one copy."""
        return _copy_frame(self._one_chrom)

    @property
    def two_chrom(self) -> pd.DataFrame:
        """Return segments compatible with sharing both copies."""
        return _copy_frame(self._two_chrom)

    @property
    def discrepant_snps(self) -> pd.DataFrame:
        """Return each stitched locus once, in genomic order."""
        return _copy_frame(self._discrepant_snps)

    @property
    def parameters(self) -> Mapping[str, object]:
        """Return thresholds, filter names, exclusion settings and map metadata."""
        return self._parameters

    @property
    def total_cm(self) -> float:
        """Sum both tables, counting a two-copy match twice and including X."""
        return float(self._one_chrom["cMs"].sum() + self._two_chrom["cMs"].sum())

    def _legacy_rsids(self) -> tuple[pd.Index, pd.Index]:
        return _copy_index(self._one_chrom_rsids), _copy_index(self._two_chrom_rsids)


def _copy_index(index: pd.Index) -> pd.Index:
    # A deep copy of a RangeIndex still shares its cached NumPy array.
    if isinstance(index, pd.RangeIndex):
        return pd.RangeIndex(index.start, index.stop, index.step, name=index.name)
    if isinstance(index, pd.CategoricalIndex):
        return pd.CategoricalIndex(
            index.set_categories(_copy_index(index.categories)), name=index.name
        )
    return index.copy(deep=True)


def _copy_frame(frame: pd.DataFrame) -> pd.DataFrame:
    copied = frame.copy(deep=True)
    copied.index = _copy_index(frame.index)
    copied.columns = _copy_index(frame.columns)
    for column in copied.select_dtypes(include="category"):
        categories = _copy_index(copied[column].cat.categories)
        copied[column] = copied[column].cat.set_categories(categories)
    return copied
