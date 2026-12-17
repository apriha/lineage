"""Exercise both resource archive layouts and the verification boundary."""

from __future__ import annotations

import gzip
import hashlib
import tarfile
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pytest

from lineage import resources
from lineage.exceptions import LineageError
from lineage.maps import GeneticMap
from lineage.resources import Resources
from tests import BaseLineageTestCase

_AUTOSOMES = tuple(str(chrom) for chrom in range(1, 23))
_X_STARTS = {"X_par1": 60_001, "X": 2_699_521, "X_par2": 154_931_044}
_ANNOTATIONS = {
    "cytoBand": b"chr1\t0\t400\tp11\tgneg\nchr1\t400\t800\tq11\tgpos25\n",
    "knownGene": b"g1\tchr1\t+\t1\t20\t2\t18\t1\t1,\t20,\t\ta1\n",
    "kgXref": b"g1\tm1\t\t\tSYMBOL\tr1\t\tsynthetic\t\t\n",
}
_ANNOTATION_FILENAMES = {
    "cytoBand": "cytoBand_hg19.txt.gz",
    "knownGene": "knownGene_hg19.txt.gz",
    "kgXref": "kgXref_hg19.txt.gz",
}


def _archive(path: Path, *, hapmap: bool) -> None:
    with (
        TemporaryDirectory() as directory,
        tarfile.open(path, "w:gz" if hapmap else "w") as archive,
    ):
        for region in _AUTOSOMES + (tuple(_X_STARTS) if hapmap else ()):
            start = _X_STARTS.get(region, 1)
            columns = ("Position(bp)", "Rate(cM/Mb)", "Map(cM)")
            if hapmap:
                name = f"genetic_map_GRCh37_chr{region}.txt"
                rows = [
                    ("Chromosome", *columns),
                    (region, start, 2.5, 0.0),
                    (region, start + 100, 0, 0.00025),
                ]
                payload = (
                    "\n".join("\t".join(map(str, row)) for row in rows) + "\n"
                ).encode()
            else:
                name = f"CEU-{region}-final.txt.gz"
                payload = gzip.compress(
                    (
                        "  ".join((*columns, "Filtered"))
                        + "\n1   2.5 0.0 0\n101 0 0.00025 0\n"
                    ).encode()
                )
            member = Path(directory) / name
            member.write_bytes(payload)
            archive.add(member, arcname=name)
        if hapmap:
            readme = Path(directory) / "README.txt"
            readme.write_bytes(b"fixture")
            archive.add(readme, arcname=readme.name)


def _no_network(*args, **kwargs):
    pytest.fail("Unexpected network access")


@pytest.fixture
def cache(tmp_path, monkeypatch):
    """Populate the cache and pin the synthetic artifacts' real checksums."""
    for name in ("HapMap2", "CEU"):
        entry = resources._MAP_FILES[name]
        path = tmp_path / entry.filename
        _archive(path, hapmap=name == "HapMap2")
        monkeypatch.setitem(
            resources._MAP_FILES,
            name,
            replace(entry, sha256=hashlib.sha256(path.read_bytes()).hexdigest()),
        )
    for name, contents in _ANNOTATIONS.items():
        entry = resources._ANNOTATIONS[name]
        payload = gzip.compress(contents)
        (tmp_path / _ANNOTATION_FILENAMES[name]).write_bytes(payload)
        if name == "cytoBand":
            monkeypatch.setitem(
                resources._ANNOTATIONS,
                name,
                replace(entry, sha256=hashlib.sha256(payload).hexdigest()),
            )

    monkeypatch.setattr("pooch.HTTPDownloader", _no_network)
    monkeypatch.setattr("pooch.core.choose_downloader", _no_network)
    return tmp_path


@pytest.mark.parametrize("name", ["HapMap2", "CEU"])
def test_get_genetic_map(cache, name):
    provider = Resources(cache)
    genetic_map = provider.get_genetic_map(name)
    assert genetic_map.name == name
    assert genetic_map.build == 37
    entry = resources._MAP_FILES[name]
    assert genetic_map.source == entry.url
    assert genetic_map.sha256 == entry.sha256
    assert genetic_map.regions == _AUTOSOMES + (
        tuple(_X_STARTS) if name == "HapMap2" else ()
    )
    for region in genetic_map.regions:
        start = _X_STARTS.get(region, 1)
        table = genetic_map.tables[region]
        pd.testing.assert_frame_equal(
            table,
            pd.DataFrame(
                {
                    "pos": pd.Series([start, start + 100], dtype="uint32"),
                    "rate": [2.5, 0.0],
                    "map": [0.0, 0.00025],
                }
            ),
        )
        table.loc[0, "rate"] = 9
        assert genetic_map.tables[region].loc[0, "rate"] == 2.5
    assert provider.get_genetic_map(name) is genetic_map
    assert Resources(cache).get_genetic_map(name) is not genetic_map


def test_cytoband_rangeindex_isolation(cache):
    provider = Resources(cache)
    index = provider.get_cytobands().index.to_numpy()
    index.setflags(write=True)
    index[0] = 77
    refreshed = provider.get_cytobands().index
    pd.testing.assert_index_equal(refreshed, pd.RangeIndex(2), exact=True)
    assert refreshed.to_numpy().tolist() == [0, 1]


def test_get_all_resources(cache):
    provider = Resources(cache)
    items = provider.get_all_resources()
    assert list(items) == [
        "genetic_map_HapMapII_GRCh37",
        "cytoBand_hg19",
        "knownGene_hg19",
        "kgXref_hg19",
    ]
    assert items["genetic_map_HapMapII_GRCh37"] is provider.get_genetic_map("HapMap2")
    bands = items["cytoBand_hg19"]
    genes = items["knownGene_hg19"]
    xref = items["kgXref_hg19"]
    assert list(bands.columns) == ["chrom", "start", "end", "name", "gie_stain"]
    assert bands.loc[0].tolist() == ["1", 0, 400, "p11", "gneg"]
    assert genes.index.name == "name"
    assert list(genes.columns) == [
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
    ]
    assert genes.loc["g1"].dropna().tolist() == [
        "1",
        "+",
        1,
        20,
        2,
        18,
        1,
        "1,",
        "20,",
        "a1",
    ]
    assert pd.isna(genes.loc["g1", "proteinID"])
    pd.testing.assert_index_equal(xref.index, pd.Index(["g1"], name="kgID"), exact=True)
    assert list(xref.columns) == [
        "mRNA",
        "spID",
        "spDisplayID",
        "geneSymbol",
        "refseq",
        "protAcc",
        "description",
        "rfamAcc",
        "tRnaName",
    ]
    assert xref.dtypes.eq(object).all()
    assert xref.loc["g1"].dropna().tolist() == ["m1", "SYMBOL", "r1", "synthetic"]
    bands.loc[0, "name"] = "edited"
    genes.loc["g1", "chrom"] = "2"
    xref.loc["g1", "geneSymbol"] = "CHANGED"
    assert provider.get_cytobands().loc[0, "name"] == "p11"
    assert provider.get_known_genes().loc["g1", "chrom"] == "1"
    assert provider.get_gene_xref().loc["g1", "geneSymbol"] == "SYMBOL"
    index = xref.index.to_numpy()
    index.setflags(write=True)
    index[0] = "edited"
    columns = xref.columns.to_numpy()
    columns.setflags(write=True)
    columns[0] = "edited"
    refreshed = provider.get_gene_xref()
    assert list(refreshed.index) == ["g1"]
    assert refreshed.columns[0] == "mRNA"


_GENE_URLS = {
    "knownGene": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/knownGene.txt.gz",
    "kgXref": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/kgXref.txt.gz",
}


def _serve_genes(monkeypatch, payloads):
    requests = []

    def download(url, output_file, pooch):
        requests.append(url)
        Path(output_file).write_bytes(payloads[url])

    monkeypatch.setattr("pooch.HTTPDownloader", lambda: download)
    return requests


def test_gene_releases_and_offline_reuse(tmp_path, monkeypatch):
    placements = b"g1\tchrUn_fixture\t-\t30\t45\t30\t45\t1\t30,\t45,\t\ta2\n"
    release_one = {
        _GENE_URLS["knownGene"]: gzip.compress(_ANNOTATIONS["knownGene"] + placements),
        _GENE_URLS["kgXref"]: gzip.compress(_ANNOTATIONS["kgXref"]),
    }
    release_two = {
        _GENE_URLS["knownGene"]: gzip.compress(
            _ANNOTATIONS["knownGene"].replace(b"\t1\t20\t", b"\t0\t22\t") + placements
        ),
        _GENE_URLS["kgXref"]: gzip.compress(
            _ANNOTATIONS["kgXref"].replace(b"SYMBOL", b"UPDATED")
        ),
    }
    cache_one = tmp_path / "one"
    provider = Resources(cache_one)
    requests = _serve_genes(monkeypatch, release_one)
    genes_one = provider.get_known_genes()
    assert requests == [_GENE_URLS["knownGene"]]
    assert {path.name for path in cache_one.iterdir()} == {"knownGene_hg19.txt.gz"}
    xref_one = provider.get_gene_xref()
    assert requests == list(_GENE_URLS.values())

    requests = _serve_genes(monkeypatch, release_two)
    provider = Resources(tmp_path / "two")
    xref_two = provider.get_gene_xref()
    assert requests == [_GENE_URLS["kgXref"]]
    genes_two = provider.get_known_genes()
    assert requests == [_GENE_URLS["kgXref"], _GENE_URLS["knownGene"]]

    for genes, xref, bounds, symbol in (
        (genes_one, xref_one, [[1, 20], [30, 45]], "SYMBOL"),
        (genes_two, xref_two, [[0, 22], [30, 45]], "UPDATED"),
    ):
        assert genes.index.tolist() == ["g1", "g1"]
        assert genes["chrom"].tolist() == ["1", "Un_fixture"]
        assert genes[["txStart", "txEnd"]].values.tolist() == bounds
        assert xref.index.tolist() == ["g1"]
        assert xref.loc["g1", "geneSymbol"] == symbol

    monkeypatch.setattr("pooch.HTTPDownloader", _no_network)
    offline = Resources(cache_one)
    pd.testing.assert_frame_equal(offline.get_known_genes(), genes_one)
    pd.testing.assert_frame_equal(offline.get_gene_xref(), xref_one)
    for name, url in _GENE_URLS.items():
        assert (cache_one / _ANNOTATION_FILENAMES[name]).read_bytes() == release_one[
            url
        ]


@pytest.mark.parametrize(
    ("name", "payload", "reason"),
    [
        ("knownGene", b"not gzip", "Not a gzipped file"),
        ("knownGene", gzip.compress(_ANNOTATIONS["knownGene"])[:-5], "end-of-stream"),
        ("knownGene", gzip.compress(b"g1\tchr1\n"), "TSV fields"),
        (
            "knownGene",
            gzip.compress(_ANNOTATIONS["knownGene"] + b"g2\tchr1\t+\t1\t20\n"),
            "TSV fields on line 2",
        ),
        (
            "kgXref",
            gzip.compress(_ANNOTATIONS["kgXref"] + b"g2\n"),
            "TSV fields on line 2",
        ),
        (
            "knownGene",
            gzip.compress(
                _ANNOTATIONS["knownGene"].replace(b"\t1\t20\t", b"\t1\t999999999\t")
            ),
            "exceeds the GRCh37 chromosome length",
        ),
        (
            "kgXref",
            gzip.compress(_ANNOTATIONS["kgXref"].replace(b"SYMBOL", b"SYM\0BOL")),
            "TSV fields on line 1",
        ),
        (
            "kgXref",
            gzip.compress(_ANNOTATIONS["kgXref"].rstrip(b"\n") + b"\textra\n"),
            "TSV fields",
        ),
        (
            "knownGene",
            gzip.compress(_ANNOTATIONS["knownGene"].replace(b"g1", b" ")),
            "transcript IDs",
        ),
        (
            "knownGene",
            gzip.compress(
                _ANNOTATIONS["knownGene"].replace(b"\t1\t20\t", b"\t20\t20\t")
            ),
            "transcript bounds",
        ),
        ("kgXref", gzip.compress(_ANNOTATIONS["kgXref"] * 2), "Repeated kgXref"),
    ],
)
def test_invalid_gene_download_is_not_cached(
    tmp_path, monkeypatch, name, payload, reason
):
    url = _GENE_URLS[name]
    _serve_genes(monkeypatch, {url: payload})
    provider = Resources(tmp_path)
    load = provider.get_known_genes if name == "knownGene" else provider.get_gene_xref
    with pytest.raises(LineageError, match=reason) as exc:
        load()
    assert _ANNOTATION_FILENAMES[name] in str(exc.value)
    assert url in str(exc.value)
    assert "fresh cache directory" in str(exc.value)
    assert not list(tmp_path.iterdir())


def test_gene_transport_failure_is_not_cached(tmp_path, monkeypatch):
    def download(url, output_file, pooch):
        Path(output_file).write_bytes(b"partial")
        raise OSError("offline")

    monkeypatch.setattr("pooch.HTTPDownloader", lambda: download)
    with pytest.raises(LineageError, match="knownGene_hg19.txt.gz.*offline") as exc:
        Resources(tmp_path).get_known_genes()
    assert _GENE_URLS["knownGene"] in str(exc.value)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("cached_xref", [False, True])
def test_incompatible_gene_pair_is_rejected(tmp_path, monkeypatch, cached_xref):
    known = gzip.compress(_ANNOTATIONS["knownGene"])
    wrong_xref = gzip.compress(_ANNOTATIONS["kgXref"].replace(b"g1", b"g2"))
    known_path = tmp_path / _ANNOTATION_FILENAMES["knownGene"]
    xref_path = tmp_path / _ANNOTATION_FILENAMES["kgXref"]
    known_path.write_bytes(known)
    if cached_xref:
        xref_path.write_bytes(wrong_xref)
        monkeypatch.setattr("pooch.HTTPDownloader", _no_network)
    else:
        _serve_genes(monkeypatch, {_GENE_URLS["kgXref"]: wrong_xref})
    provider = Resources(tmp_path)
    assert provider.get_known_genes().index.tolist() == ["g1"]
    with pytest.raises(LineageError, match="Transcript IDs do not match") as exc:
        provider.get_gene_xref()
    for name, url in _GENE_URLS.items():
        assert _ANNOTATION_FILENAMES[name] in str(exc.value)
        assert url in str(exc.value)
    assert known_path.read_bytes() == known
    if cached_xref:
        assert xref_path.read_bytes() == wrong_xref
    else:
        assert not xref_path.exists()


def test_malformed_existing_gene_file_is_preserved(tmp_path, monkeypatch):
    path = tmp_path / "knownGene_hg19.txt.gz"
    path.write_bytes(b"malformed")
    monkeypatch.setattr("pooch.HTTPDownloader", _no_network)
    with pytest.raises(LineageError, match="knownGene_hg19.txt.gz"):
        Resources(tmp_path).get_known_genes()
    assert path.read_bytes() == b"malformed"


@pytest.mark.parametrize("condition", ["missing", "replace", "corrupt", "transport"])
def test_download_verification(cache, monkeypatch, condition):
    entry = resources._ANNOTATIONS["cytoBand"]
    cached = cache / entry.filename
    valid_bytes = cached.read_bytes()
    if condition in ("replace", "corrupt"):
        cached.write_bytes(b"old corrupt bytes")
    else:
        cached.unlink()

    def download(url, output_file, pooch):
        assert url == entry.url
        if condition == "transport":
            raise OSError("offline")
        Path(output_file).write_bytes(
            valid_bytes if condition in ("missing", "replace") else b"bad download"
        )

    monkeypatch.setattr("pooch.core.choose_downloader", lambda url, **kwargs: download)
    provider = Resources(cache)
    if condition in ("missing", "replace"):
        assert provider.get_cytobands().loc[0, "name"] == "p11"
        assert cached.read_bytes() == valid_bytes
    else:
        with pytest.raises(LineageError) as exc:
            provider.get_cytobands()
        assert entry.filename in str(exc.value)
        assert entry.url in str(exc.value)
        assert isinstance(
            exc.value.__cause__, OSError if condition == "transport" else ValueError
        )
        if condition == "corrupt":
            assert cached.read_bytes() == b"old corrupt bytes"
        else:
            assert not cached.exists()


def test_invalid_map_and_snps_identity(tmp_path, monkeypatch):
    monkeypatch.setattr("pooch.core.choose_downloader", _no_network)
    snps = object()
    provider = Resources(tmp_path, snps_resources=snps)
    assert provider.snps_resources is snps
    with pytest.raises(AttributeError):
        provider.snps_resources = None
    with pytest.raises(ValueError, match="unknown.*HapMap2.*CEU"):
        provider.get_genetic_map("unknown")
    assert list(tmp_path.iterdir()) == []


def test_explicit_and_default_caches_are_independent(cache, monkeypatch):
    monkeypatch.setattr("pooch.os_cache", lambda name: cache / name)
    default_dir = cache / "lineage"
    default_dir.mkdir()
    entry = resources._ANNOTATIONS["cytoBand"]
    (default_dir / entry.filename).write_bytes(
        gzip.compress(b"chr1\t0\t400\tp12\tgneg\n", mtime=0)
    )

    explicit = Resources(cache)
    assert explicit.get_cytobands().loc[0, "name"] == "p11"

    default_path = default_dir / entry.filename
    monkeypatch.setitem(
        resources._ANNOTATIONS,
        "cytoBand",
        replace(entry, sha256=hashlib.sha256(default_path.read_bytes()).hexdigest()),
    )
    assert Resources().get_cytobands().loc[0, "name"] == "p12"
    assert explicit.get_cytobands().loc[0, "name"] == "p11"


def test_relative_cache_survives_chdir(cache, monkeypatch):
    monkeypatch.chdir(cache.parent)
    provider = Resources(cache.name)
    monkeypatch.chdir(cache)
    assert provider.get_cytobands().loc[0, "name"] == "p11"


class TestDownloadedResources(BaseLineageTestCase):
    def test_downloaded_resources(self):
        if not self.downloads_enabled:
            self.skipTest("DOWNLOADS_ENABLED is disabled")
        provider = Resources("resources")
        defaults = provider.get_all_resources()
        hapmap = defaults.pop("genetic_map_HapMapII_GRCh37")
        assert isinstance(hapmap, GeneticMap)
        assert hapmap.regions == _AUTOSOMES + tuple(_X_STARTS)
        assert all(
            isinstance(df, pd.DataFrame) and not df.empty for df in defaults.values()
        )
        assert provider.get_genetic_map("CEU").regions == _AUTOSOMES
