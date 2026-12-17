"""Fixture-backed resource providers for offline analysis tests."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from lineage._grch37 import LENGTHS, PAR1, PAR2
from lineage.exceptions import LineageError
from lineage.maps import GeneticMap
from lineage.resources import ResourceProvider, _UnknownMap


@dataclass
class FakeResources:
    """Supply test maps and annotations without accessing the cache."""

    maps: dict[str, GeneticMap] = field(default_factory=dict)
    cytobands: pd.DataFrame = field(default_factory=pd.DataFrame)
    known_genes: pd.DataFrame = field(default_factory=pd.DataFrame)
    gene_xref: pd.DataFrame = field(default_factory=pd.DataFrame)
    fail_cytobands: bool = False
    map_provider: ResourceProvider | None = None

    def get_genetic_map(self, name: str) -> GeneticMap:
        try:
            return self.maps[name]
        except KeyError as exc:
            if self.map_provider is not None:
                return self.map_provider.get_genetic_map(name)
            raise _UnknownMap(f"Unknown genetic map {name!r}") from exc

    def get_cytobands(self) -> pd.DataFrame:
        if self.fail_cytobands:
            raise LineageError("Fixture could not retrieve cytobands")
        return self.cytobands.copy()

    def get_known_genes(self) -> pd.DataFrame:
        return self.known_genes.copy()

    def get_gene_xref(self) -> pd.DataFrame:
        return self.gene_xref.copy()


def map_from_frames(name: str, frames: dict[str, pd.DataFrame]) -> GeneticMap:
    """Split fixture X rows into their GRCh37 regions."""
    tables = frames.copy()
    if "X" in tables:
        x = tables.pop("X")
        par1 = x["pos"].between(*PAR1)
        par2 = x["pos"].between(*PAR2)
        for region, mask in (("X_par1", par1), ("X", ~(par1 | par2)), ("X_par2", par2)):
            if mask.any():
                tables[region] = x.loc[mask]
    return GeneticMap.from_frames(name, tables)


def synthetic_genetic_map() -> dict[str, pd.DataFrame]:
    """Make alternating 0.5 and 1.5 cM/Mb intervals on each chromosome."""
    tables = {}
    for i, (chrom, length) in enumerate(LENGTHS.items()):
        pos = np.arange(1_000_000, length, 10_000_000, dtype=np.int64)
        pos = np.r_[pos, length]
        rate = np.resize([0.5, 1.5] if i % 2 == 0 else [1.5, 0.5], len(pos))
        cm = np.r_[0, np.cumsum(rate[:-1] * np.diff(pos) / 1e6)]
        tables[chrom] = pd.DataFrame({"pos": pos, "rate": rate, "map": cm})
    return tables
