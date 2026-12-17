"""Download and load GRCh37 maps and annotations.

The `UCSC Genome Browser <https://genome.ucsc.edu/>`_ [#Casper2026]_ provides
cytobands, transcripts and gene cross-references as `downloadable tables
<https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/>`_. The UCSC
Table Browser [#Karolchik2004]_ describes their fields. Coordinates refer
to UCSC's hg19 (GRCh37) assembly [#UCSChg19]_ of the human genome
[#HumanGenome2001]_.

References
----------
.. [#Casper2026] Casper J et al. (2026). The UCSC Genome Browser database:
   2026 update. Nucleic Acids Res. 54, D1331–D1335.
   https://doi.org/10.1093/nar/gkaf1250
.. [#Karolchik2004] Karolchik D et al. (2004). The UCSC Table Browser data
   retrieval tool. Nucleic Acids Res. 32, D493–D496.
   https://doi.org/10.1093/nar/gkh103
.. [#UCSChg19] Hiram Clawson, Brooke Rhead, Pauline Fujita, Ann Zweig, Katrina
   Learned, Donna Karolchik and Robert Kuhn (2009). UCSC Genome Browser,
   hg19 (GRCh37).
   https://genome.ucsc.edu/goldenPath/credits
.. [#HumanGenome2001] International Human Genome Sequencing Consortium (2001).
   Initial sequencing and analysis of the human genome. Nature 409, 860–921.
   https://doi.org/10.1038/35057062
"""

from __future__ import annotations

import gzip
import tarfile
import zlib
from collections.abc import Callable
from dataclasses import dataclass
from io import BytesIO
from os import PathLike
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from typing import Generic, Protocol, TypeVar

import pandas as pd
import pooch

from lineage._grch37 import LENGTHS, REGIONS
from lineage.exceptions import LineageError
from lineage.maps import GeneticMap

__all__ = ["ResourceProvider", "Resources"]


class ResourceProvider(Protocol):
    """Supply GRCh37 maps and annotations to lineage analyses.

    Providers raise ``LineageError`` if a requested resource cannot be fetched.
    """

    def get_genetic_map(self, name: str) -> GeneticMap: ...
    def get_cytobands(self) -> pd.DataFrame: ...
    def get_known_genes(self) -> pd.DataFrame: ...
    def get_gene_xref(self) -> pd.DataFrame: ...


class _UnknownMap(ValueError):
    """The requested map name is unknown."""


_T = TypeVar("_T")


@dataclass(frozen=True, slots=True)
class _File(Generic[_T]):
    filename: str
    url: str
    sha256: str | None
    loader: Callable[[Path, str], _T]
    source: str
    terms: str


_AUTOSOMES = tuple(chrom for chrom in LENGTHS if chrom != "X")
_COLUMNS = {"Position(bp)": "pos", "Rate(cM/Mb)": "rate", "Map(cM)": "map"}


def _read_map(
    path: Path, names: dict[str, str], *, gzipped: bool
) -> dict[str, pd.DataFrame]:
    frames = {}
    with tarfile.open(path, "r:*") as archive:
        for member in archive:
            region = names.get(PurePosixPath(member.name).name)
            if region is None or not member.isfile():
                continue
            stream = archive.extractfile(member)
            if stream is None:
                raise ValueError(f"Cannot read {member.name} in {path.name}")
            with stream:
                frames[region] = pd.read_csv(
                    stream,
                    sep=r"\s+" if gzipped else "\t",
                    compression="gzip" if gzipped else None,
                    usecols=list(_COLUMNS),
                ).rename(columns=_COLUMNS)
    missing = set(names.values()) - frames.keys()
    if missing:
        raise ValueError(
            f"Missing regions in {path.name}: {', '.join(sorted(missing))}"
        )
    return frames


def _load_hapmap(path: Path, _name: str) -> dict[str, pd.DataFrame]:
    """Read the HapMap Phase II map [#HapMap2007]_.

    Adam Auton lifted the map from build 35 to GRCh37 [#Auton2010]_.
    """
    names = {f"genetic_map_GRCh37_chr{region}.txt": region for region in REGIONS}
    return _read_map(path, names, gzipped=False)


def _load_omni(path: Path, name: str) -> dict[str, pd.DataFrame]:
    """Read one population's phased OMNI map [#Auton2013]_ [#ThousandGenomes2015]_."""
    names = {f"{name}-{chrom}-final.txt.gz": chrom for chrom in _AUTOSOMES}
    return _read_map(path, names, gzipped=True)


def _load_cytobands(path: Path, _name: str) -> pd.DataFrame:
    """Read cytoBand with column names adapted from Ryan Dale [#DaleIdeograms]_."""
    df = pd.read_csv(
        path, names=["chrom", "start", "end", "name", "gie_stain"], sep="\t"
    )
    df["chrom"] = df["chrom"].str.removeprefix("chr")
    return df


def _read_gene_table(
    path: Path, columns: list[str], *, object_dtype: bool = False
) -> pd.DataFrame:
    with gzip.open(path, "rb") as compressed, BytesIO(compressed.read()) as records:
        for number, row in enumerate(records, 1):
            if row.count(b"\t") != len(columns) - 1 or b"\0" in row:
                raise ValueError(f"Invalid TSV fields on line {number}")
        records.seek(0)
        table = pd.read_csv(
            records,
            header=None,
            index_col=0,
            sep="\t",
            dtype=object if object_dtype else None,
        )
    if table.shape[1] != len(columns) - 1:
        raise ValueError(
            f"Expected {len(columns)} TSV fields, found {table.shape[1] + 1}"
        )
    table.columns = pd.Index(columns[1:])
    table.index.name = columns[0]
    if (
        table.empty
        or not table.index.astype("string").str.fullmatch(r"\S+", na=False).all()
    ):
        raise ValueError("Missing or invalid transcript IDs")
    return table


def _load_known_genes(path: Path, _name: str) -> pd.DataFrame:
    table = _read_gene_table(
        path,
        [
            "name",
            "chrom",
            "strand",
            "txStart",
            "txEnd",
            "cdsStart",
            "cdsEnd",
            "exonCount",
            "exonStarts",
            "exonEnds",
            "proteinID",
            "alignID",
        ],
    )
    start = table["txStart"]
    end = table["txEnd"]
    if (
        not table["chrom"].astype("string").str.fullmatch(r"chr\S+").fillna(False).all()
        or not pd.api.types.is_integer_dtype(start.dtype)
        or not pd.api.types.is_integer_dtype(end.dtype)
        or not ((start >= 0) & (end > start)).all()
    ):
        raise ValueError("Invalid chromosome or transcript bounds")
    table["chrom"] = table["chrom"].str.removeprefix("chr")
    if end.gt(table["chrom"].map(LENGTHS)).any():
        raise ValueError("Transcript end exceeds the GRCh37 chromosome length")
    return table


def _load_gene_xref(path: Path, _name: str) -> pd.DataFrame:
    table = _read_gene_table(
        path,
        [
            "kgID",
            "mRNA",
            "spID",
            "spDisplayID",
            "geneSymbol",
            "refseq",
            "protAcc",
            "description",
            "rfamAcc",
            "tRnaName",
        ],
        object_dtype=True,
    )
    if not table.index.is_unique:
        raise ValueError("Repeated kgXref transcript IDs")
    return table


_HAPMAP = "genetic_map_HapMapII_GRCh37.tar.gz"
_OMNI = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20130507_omni_recombination_rates/"
_UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/"
_UCSC_TERMS = "https://genome.ucsc.edu/license/"

_MAP_FILES = {
    "HapMap2": _File(
        _HAPMAP,
        "https://ftp.ncbi.nlm.nih.gov/hapmap/recombination/2011-01_phaseII_B37/"
        + _HAPMAP,
        "8287508135f43a4266bf34fae34988d69e5ebf356e450d7e1d8ce45a83e61468",
        _load_hapmap,
        "HapMap Phase II GRCh37",
        "https://www.genome.gov/12514423/2004-release-international-hapmap-consortium-widens-data-access",
    )
}
for _pop, _hash in {
    "ACB": "eada85a5ce942fe505584a945d9288765b364298b60e543fc30c8a4801810f63",
    "ASW": "b3b9198de73a18acf3e83884cd230be5c832cada484ad30b721c0498e7a5f621",
    "CDX": "1c829a7baad62bbbc82a588ba8bfc31de0639bc09ceba1aa51c1ab76bc755137",
    "CEU": "10760fa8f3be2f70709bf2f5c0d84628dbffe0b2042ba422aba3afbabb5ed74d",
    "CHB": "39cfb5b35585107e1b21486bca654fdef0b2c23088f710a7071bf549677fb072",
    "CHS": "3060b9cce29111935970b6bfe01cca026c78aa80acafe60516c6d72d51e8fbe0",
    "CLM": "98f20b42201c047add2b60a69cb1f08728bae078b7d943351dca1afe30605a44",
    "FIN": "377fe6d68eb5446135e64b86aa70a15db562914c4400c2a99fca2ba0da0ad6af",
    "GBR": "bf36c978a67d3a7abbb4cef069bf59d09b0e93d457825ae92462cbe8cdbca0d3",
    "GIH": "b65b9133d6bcd1f5cdb79b1c84d0bbce70f3c9dbf8034c167185b76ab63ae55f",
    "IBS": "71d47e6805127e7623553f6c25411e0c448056bfef3305418631e241985db693",
    "JPT": "5b39ee90b7a6caef17fe6eb40abe1ad1fd38a103fec5f1bf266cc66cb5ddba16",
    "KHV": "604cc699c33e69fcfc3f54439e490d4d3be23eccce2d390761ece819b868559a",
    "LWK": "c459af926e902a73298b75939390ebf51dcef5b377013892da54e507db87dca3",
    "MKK": "7e53a6b2fe2adcdf43ced5bcd9328d6e4cab423b11dbd0860eb5b3722c52ee2f",
    "MXL": "33ab7ad3e4d5711047dea6e402e29f64ca907cc2e4f8c3a7eb6c5f5b9105e86c",
    "PEL": "6643bb46993c62af65c9483f8790c688d9356717ae9706a8c9134a2c97be72d9",
    "PUR": "1eb07769be787b8f704fe0be8ce1db6c230b1c4ad625fdb36d4ae76e0aa0062e",
    "TSI": "6176d49bf7e4f9d3142acfdcfd67c8ecd4e34af43aa92c0db2f9abb65c8ffc05",
    "YRI": "bf2661bb5ce21ca1cdff0815459c854586f79b069bf48101655e9b2bc0851d41",
}.items():
    _filename = f"{_pop}_omni_recombination_20130507.tar"
    _MAP_FILES[_pop] = _File(
        _filename,
        _OMNI + _filename,
        _hash,
        _load_omni,
        "1000 Genomes phased OMNI, 2013-05-07",
        "https://www.internationalgenome.org/faq/do-i-need-permission-to-use-igsr-data-in-my-own-scientific-research/",
    )

_ANNOTATIONS = {
    "cytoBand": _File(
        "cytoBand_hg19.txt.gz",
        _UCSC + "cytoBand.txt.gz",
        "f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba",
        _load_cytobands,
        "UCSC hg19",
        _UCSC_TERMS,
    ),
    "knownGene": _File(
        "knownGene_hg19.txt.gz",
        _UCSC + "knownGene.txt.gz",
        None,
        _load_known_genes,
        "UCSC hg19",
        _UCSC_TERMS,
    ),
    "kgXref": _File(
        "kgXref_hg19.txt.gz",
        _UCSC + "kgXref.txt.gz",
        None,
        _load_gene_xref,
        "UCSC hg19",
        _UCSC_TERMS,
    ),
}


class Resources:
    """Load GRCh37 maps and annotations on demand.

    Parameters
    ----------
    cache_dir : str or os.PathLike, optional
        Cache directory. Defaults to the lineage cache for the operating system.
    snps_resources : object, optional
        Provider available through the ``snps_resources`` property.
    """

    def __init__(
        self,
        cache_dir: str | PathLike[str] | None = None,
        *,
        snps_resources: object | None = None,
    ) -> None:
        self._cache_dir = Path(
            pooch.os_cache("lineage") if cache_dir is None else cache_dir
        ).resolve()
        self._snps_resources = snps_resources
        self._maps: dict[str, GeneticMap] = {}
        self._annotations: dict[str, pd.DataFrame] = {}

    @property
    def snps_resources(self) -> object | None:
        """The provider supplied for use with snps, if any."""
        return self._snps_resources

    def get_genetic_map(self, name: str) -> GeneticMap:
        """Return the named GRCh37 map.

        Parameters
        ----------
        name : str
            ``HapMap2`` selects the HapMap Phase II map [#HapMap2007]_ lifted
            to GRCh37 by Adam Auton [#Auton2010]_. A population code such as
            ``CEU`` selects one of Auton's maps [#Auton2013]_ generated from
            phased OMNI data from the 1000 Genomes Project [#ThousandGenomes2015]_.

        Returns
        -------
        GeneticMap
            HapMap II covers the autosomes and three separate regions of X.
            The population maps cover the autosomes only.

        Raises
        ------
        ValueError
            If the map name is unknown or the source data is invalid.
        LineageError
            If the file cannot be retrieved and verified.

        References
        ----------
        .. [#HapMap2007] International HapMap Consortium (2007). A second generation
           human haplotype map of over 3.1 million SNPs. Nature 449, 851–861.
           https://doi.org/10.1038/nature06258
        .. [#Auton2010] Adam Auton (2010). Build 35 to GRCh37 liftover. README.txt
           in the `NCBI HapMap Phase II GRCh37 archive
           <https://ftp.ncbi.nlm.nih.gov/hapmap/recombination/2011-01_phaseII_B37/genetic_map_HapMapII_GRCh37.tar.gz>`_.
        .. [#Auton2013] Adam Auton (2013). Genetic maps generated from the 1000G
           phased OMNI data. `1000 Genomes Project README, May 7
           <https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20130507_omni_recombination_rates/README_omni_recombination_20130507>`_.
        .. [#ThousandGenomes2015] 1000 Genomes Project Consortium (2015).
           A global reference for human genetic variation. Nature 526, 68–74.
           https://doi.org/10.1038/nature15393
        """
        if name not in _MAP_FILES:
            choices = ", ".join(_MAP_FILES)
            raise _UnknownMap(
                f"Unknown genetic map {name!r}. Available maps: {choices}"
            )
        if name not in self._maps:
            entry = _MAP_FILES[name]
            self._maps[name] = GeneticMap.from_frames(
                name,
                entry.loader(self._fetch(entry), name),
                source=entry.url,
                sha256=entry.sha256,
            )
        return self._maps[name]

    def get_cytobands(self) -> pd.DataFrame:
        """Return a copy of the hg19 cytoBand table.

        The column names follow Ryan Dale's chromosome plotting example
        [#DaleIdeograms]_, with ``gieStain`` renamed to ``gie_stain``.

        References
        ----------
        .. [#DaleIdeograms] Ryan Dale (2016). Plot chromosome ideograms along with
           other genomic data. GitHub Gist, December 5 revision.
           https://gist.github.com/daler/c98fc410282d7570efc3/81684a7a5e7207c3bb8c4ed6d633eaea0d6c45c2#file-ideograms-py
        """
        return self._annotation("cytoBand")

    def get_known_genes(self) -> pd.DataFrame:
        """Return a copy of the hg19 knownGene table, indexed by transcript name.

        UCSC uses GENCODE annotations for this table [#Mudge2025]_.

        References
        ----------
        .. [#Mudge2025] Mudge JM et al. (2025). GENCODE 2025: reference gene
           annotation for human and mouse. Nucleic Acids Res. 53, D966–D975.
           https://doi.org/10.1093/nar/gkae1078
        """
        return self._annotation("knownGene")

    def get_gene_xref(self) -> pd.DataFrame:
        """Return a copy of the hg19 kgXref table, indexed by kgID.

        Join ``kgXref.kgID`` to ``knownGene.name`` to look up each transcript's
        gene symbol and description [#UCSCJoin]_.

        References
        ----------
        .. [#UCSCJoin] UCSC Genome Browser (2026). `Known Gene ID table
           relationships in all.joiner
           <https://github.com/ucscGenomeBrowser/kent/blob/b6aee4c6471cddebd638fec8dbb988c29a69bc22/src/hg/makeDb/schema/all.joiner#L2059-L2098>`_.
        """
        return self._annotation("kgXref")

    def get_all_resources(self) -> dict[str, GeneticMap | pd.DataFrame]:
        """Load HapMap2 and the three hg19 annotation tables."""
        return {
            "genetic_map_HapMapII_GRCh37": self.get_genetic_map("HapMap2"),
            "cytoBand_hg19": self.get_cytobands(),
            "knownGene_hg19": self.get_known_genes(),
            "kgXref_hg19": self.get_gene_xref(),
        }

    def _annotation(self, name: str) -> pd.DataFrame:
        if name not in self._annotations:
            entry = _ANNOTATIONS[name]
            self._annotations[name] = (
                self._gene_annotation(entry, name)
                if entry.sha256 is None
                else entry.loader(self._fetch(entry), name)
            )
        table = self._annotations[name].copy()
        index = table.index
        if isinstance(index, pd.RangeIndex):
            table.index = pd.RangeIndex(
                index.start, index.stop, index.step, name=index.name
            )
        else:
            table.index = index.copy(deep=True)
        table.columns = table.columns.copy(deep=True)
        return table

    def _gene_annotation(self, entry: _File[pd.DataFrame], name: str) -> pd.DataFrame:
        destination = self._cache_dir / entry.filename

        def load(path: Path) -> pd.DataFrame:
            table = entry.loader(path, name)
            self._check_gene_pair(name, table)
            return table

        try:
            if not (destination.exists() or destination.is_symlink()):
                self._cache_dir.mkdir(parents=True, exist_ok=True)
                with TemporaryDirectory(dir=self._cache_dir) as directory:
                    staged = Path(directory) / entry.filename
                    pooch.HTTPDownloader()(entry.url, str(staged), None)
                    table = load(staged)
                    if not (destination.exists() or destination.is_symlink()):
                        staged.replace(destination)
                        return table
            return load(destination)
        except (OSError, EOFError, ValueError, zlib.error) as exc:
            raise LineageError(
                f"Could not load {entry.filename} from {entry.url}: {exc}. "
                "Check your network connection and cache directory, or use a fresh "
                "cache directory to obtain matching gene tables."
            ) from exc

    def _check_gene_pair(self, name: str, table: pd.DataFrame) -> None:
        other = "kgXref" if name == "knownGene" else "knownGene"
        if other not in self._annotations:
            return
        ids = table.index.unique()
        other_entry = _ANNOTATIONS[other]
        other_ids = self._annotations[other].index.unique()
        if len(ids) != len(other_ids) or not ids.isin(other_ids).all():
            raise ValueError(
                f"Transcript IDs do not match {other_entry.filename} from {other_entry.url}"
            )

    def _fetch(self, entry: _File[_T]) -> Path:
        try:
            return Path(
                pooch.retrieve(
                    url=entry.url,
                    known_hash=entry.sha256,
                    fname=entry.filename,
                    path=self._cache_dir,
                )
            )
        except (OSError, ValueError) as exc:
            raise LineageError(
                f"Could not retrieve and verify {entry.filename} from {entry.url}. "
                "Check your network connection and cache directory, or supply "
                f"a cached file with SHA-256 {entry.sha256}."
            ) from exc
