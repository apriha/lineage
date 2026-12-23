from __future__ import annotations

import os
import tempfile
from contextlib import chdir
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from lineage import PILEUP_REGIONS, Individual, Lineage
from lineage.maps import GeneticMap
from lineage.reconstruction.encoding import encode as _encode
from tests import BaseLineageTestCase
from tests.support.fake_resources import FakeResources, map_from_frames
from tests.test_config import SHARED_GENE_COUNTS


class TestLineage(BaseLineageTestCase):
    def get_discordant_snps(self, ind, df):
        ind._build = 37

        snps = df.loc[:, ["chrom", "pos", ind.name]]
        snps = snps.rename(columns={ind.name: "genotype"})

        ind._snps = snps

        return ind

    def _discordance_people(self, frame: pd.DataFrame) -> list[Individual]:
        """Use each column after chrom and pos as one participant's calls."""
        return [
            self.get_discordant_snps(self.l.create_individual(name), frame)
            for name in frame.columns[2:]
        ]

    def _generate_test_genetic_map(
        self,
        chrom="1",
        pos=(1, 111700001),
        rate=(140.443968 / (111700001 / 1e6), 0),
        map_cMs=(0.000000, 140.443968),
        **kwargs,
    ):
        return {
            chrom: pd.DataFrame(
                {
                    "pos": pos,
                    "rate": rate,
                    "map": map_cMs,
                }
            ),
        }

    def _generate_test_cytoBand_hg19(self):
        return pd.DataFrame(
            {
                "chrom": ["1"],
                "start": [0],
                "end": [111800001],
                "name": ["test"],
                "gie_stain": ["gneg"],
            }
        )

    def _generate_test_gene_dfs(
        self,
        chrom="1",
        test_case="default",
        txStart1=1000000,
        txEnd1=2000000,
        txStart2=111600000,
        txEnd2=111800000,
        **kwargs,
    ):
        len1 = SHARED_GENE_COUNTS[test_case]["len1"]
        len2 = SHARED_GENE_COUNTS[test_case].get("len2", len1)
        diff = len2 - len1
        txStart = [txStart1] * len1
        txStart.extend([txStart2] * diff)
        txEnd = [txEnd1] * len1
        txEnd.extend([txEnd2] * diff)

        kg = pd.DataFrame(
            {
                "name": [f"g{i}" for i in range(len2)],
                "chrom": [chrom] * len2,
                "strand": ["+"] * len2,
                "txStart": txStart,
                "txEnd": txEnd,
                "proteinID": ["g"] * len2,
            }
        )
        kg = kg.set_index("name")

        kgXref = pd.DataFrame(
            {
                "kgID": [f"g{i}" for i in range(len2)],
                "geneSymbol": ["s"] * len2,
                "refseq": ["s"] * len2,
                "description": ["s"] * len2,
            }
        )
        kgXref = kgXref.set_index("kgID")

        return kg, kgXref

    def run_find_shared_dna_test_X(self, f):
        self.run_find_shared_dna_test(
            f,
            chrom="X",
            pos=(2_695_340, 2_699_521, 154_929_412, 155_200_000),
            rate=(20.0, 1.0, 1.0, 40.0),
            map_cMs=(20.837792, 0.0, 180.837755, 0.347344),
            test_case="X_chrom",
            txStart1=3_000_000,
            txEnd1=4_000_000,
            txStart2=150_000_000,
            txEnd2=154_000_000,
        )

    def run_find_shared_dna_test_1000G(self, f):
        self.run_find_shared_dna_test(
            f,
            HapMap2=False,
            pos=(1, 43800001),
            rate=(63.0402663602 / (43800001 / 1e6), 0),
            map_cMs=(0.0, 63.0402663602),
            test_case="1000G",
        )

    def run_find_shared_dna_test(self, f, HapMap2=True, test_case="default", **kwargs):
        if self.downloads_enabled:
            f()
        else:
            name = "HapMap2" if HapMap2 else "CEU"
            genetic_map = map_from_frames(
                name, self._generate_test_genetic_map(**kwargs)
            )
            cytobands = self._generate_test_cytoBand_hg19()
            kg, xref = self._generate_test_gene_dfs(test_case=test_case, **kwargs)
            provider = FakeResources({name: genetic_map}, cytobands, kg, xref)
            with patch("lineage.Resources", return_value=provider):
                f()

    def _assert_autosomal_segment(
        self, segments, *, end=111_700_001, snps=11_060, full_cm=140.443968
    ):
        segment = segments.loc[1]
        assert (segment["start"], segment["end"], segment["snps"]) == (
            10_001,
            end,
            snps,
        )
        cm = full_cm if self.downloads_enabled else full_cm * (end - 10_001) / (end - 1)
        np.testing.assert_allclose(segment["cMs"], cm)

    def _assert_x_segment(self, segments, *, end, snps):
        segment = segments.loc[1]
        assert (segment["start"], segment["end"], segment["snps"]) == (
            2_700_001,
            end,
            snps,
        )
        cm = 180.837755
        if not self.downloads_enabled:
            cm *= (154_929_412 - 2_700_001) / (154_929_412 - 2_699_521)
        np.testing.assert_allclose(segment["cMs"], cm)

    def _assert_shared_genes(self, shared_genes, test_case, key="len1"):
        if self.downloads_enabled:
            # downloaded gene resources are updated upstream, so only verify genes were found
            self.assertGreater(len(shared_genes), 0)
        else:
            self.assertEqual(len(shared_genes), SHARED_GENE_COUNTS[test_case][key])

    def _assert_exists(self, files, idx):
        for i, file in enumerate(files):
            if i in idx:
                self.assertTrue(os.path.exists(file))

    def _assert_does_not_exist(self, files, idx):
        for i, file in enumerate(files):
            if i in idx:
                self.assertFalse(os.path.exists(file))

    def _make_file_exist_assertions(
        self, inds, exist="all", genetic_map="HapMap2", output_dir="output"
    ):
        filename_details = f"{inds}_0p75cM_1100snps_GRCh37_{genetic_map}"
        files = [
            os.path.join(output_dir, f"shared_dna_one_chrom_{filename_details}.csv"),
            os.path.join(output_dir, f"shared_dna_two_chroms_{filename_details}.csv"),
            os.path.join(output_dir, f"shared_genes_one_chrom_{filename_details}.csv"),
            os.path.join(output_dir, f"shared_genes_two_chroms_{filename_details}.csv"),
            os.path.join(output_dir, f"shared_dna_{filename_details}.png"),
        ]

        if exist == "all":
            self._assert_exists(files, list(range(5)))
        elif exist == "none":
            self._assert_does_not_exist(files, list(range(5)))
        elif exist == "one_chrom":
            self._assert_exists(files, [0, 2, 4])
            self._assert_does_not_exist(files, [1, 3])
        elif exist == "plots":
            self._assert_exists(files, [4])
            self._assert_does_not_exist(files, list(range(4)))

    def test_find_discordant_snps(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)
            df = pd.read_csv(
                "tests/input/discordant_snps.csv",
                na_values="--",
                index_col="rsid",
                dtype={"chrom": object, "pos": np.int64},
            )
            child, mother, father = self._discordance_people(df)
            pair = ln.find_discordant_snps(child, mother, save_output=True)
            trio = ln.find_discordant_snps(child, mother, father, save_output=True)
            assert pair.index.tolist() == [
                "rs34",
                "rs47",
                "rs48",
                "rs49",
                "rs50",
                "rs106",
                "rs110",
                "rs111",
                "rs112",
                "rs113",
            ]
            assert trio.index.tolist() == [
                "rs30",
                "rs34",
                "rs38",
                "rs42",
                "rs46",
                "rs47",
                "rs48",
                "rs49",
                "rs50",
                "rs60",
                "rs75",
                "rs85",
                "rs100",
                "rs102",
                "rs106",
                "rs110",
                "rs111",
                "rs112",
                "rs113",
                "rs114",
                "rs118",
                "rs122",
            ]
            for names, result in (("C1_M1", pair), ("C1_M1_F1", trio)):
                path = Path(tmpdir) / f"discordant_snps_{names}_GRCh37.csv"
                saved = pd.read_csv(
                    path,
                    comment="#",
                    index_col="rsid",
                    na_values="--",
                    dtype={"rsid": str, **result.dtypes.to_dict()},
                )
                pd.testing.assert_frame_equal(saved, result)

    def test_discordance_validates_build_before_processing(self) -> None:
        builds: dict[str, int | None] = {"C1": 37, "M1": 37, "F1": 37}
        people = self._discordance_people(
            pd.DataFrame(
                {"chrom": "1", "pos": 1, "C1": "AA", "M1": "GG", "F1": "GG"},
                index=["rs1"],
            )
        )
        with (
            tempfile.TemporaryDirectory() as tmpdir,
            patch.object(Individual, "build", property(lambda ind: builds[ind.name])),
            patch.object(Individual, "remap") as remap,
        ):
            ln = Lineage(output_dir=tmpdir)
            for name in builds:
                for build in (36, 38, 0, None):
                    builds[name] = build
                    with (
                        self.subTest(name=name, build=build),
                        self.assertRaisesRegex(ValueError, f"{name}.*GRCh37"),
                    ):
                        ln.find_discordant_snps(*people, save_output=True)
                builds[name] = 37
            assert list(Path(tmpdir).iterdir()) == []
        remap.assert_not_called()

    def test_discordance_rejects_duplicate_names_and_column_collisions(self) -> None:
        child, first_parent, second_parent = [
            self.simulate_snps(self.l.create_individual(name), pos_max=2)
            for name in ("C1", "M-1", "M_1")
        ]
        with self.assertRaisesRegex(ValueError, "Duplicate participant name"):
            self.l.find_discordant_snps(child, child)
        with self.assertRaisesRegex(ValueError, "Duplicate genotype column"):
            self.l.find_discordant_snps(child, first_parent, second_parent)

    def test_all_discordant_rows_are_independent(self) -> None:
        df = pd.DataFrame(
            {"chrom": "1", "pos": [1, 2], "C1": "AA", "M1": "GG"},
            index=pd.Index(["1:1", "1:2"], name="rsid"),
        )
        child, mother = self._discordance_people(df)
        result = self.l.find_discordant_snps(child, mother)
        assert result.index.isna().tolist() == [True, True]
        assert result["pos"].tolist() == [1, 2]
        result["genotype_C1"].array[0] = "TT"
        result["pos"].array[0] = 3
        index = result.index.to_numpy()
        index.setflags(write=True)
        index[0] = "rs3"
        assert child.snps["genotype"].tolist() == ["AA", "AA"]
        assert child.snps["pos"].tolist() == [1, 2]
        assert child.snps.index.tolist() == ["1:1", "1:2"]
        mother.snps["genotype"].array[1] = "CC"
        assert result["genotype_M1"].tolist() == ["GG", "GG"]

    def test_discordance_exclusions_and_empty_schema(self) -> None:
        df = pd.DataFrame(
            {
                "chrom": ["1", "1", "1", "1", "1", "1", "X", "Y", "MT"],
                "pos": [1, 2, 3, 4, 5, 6, 60_001, 1, 1],
                "C1": ["AG", "AA", "ID", "BB", None, "A", "AG", "AA", "A"],
                "M1": ["GA", "AG", "AA", "AA", "AA", "G", "CC", "GG", "G"],
            },
            index=pd.Index([f"rs{i}" for i in range(1, 10)], name="rsid"),
        )
        child, mother = self._discordance_people(df)
        expected = pd.DataFrame(
            {
                "chrom": pd.Series(dtype=object),
                "pos": pd.Series(dtype=np.uint32),
                "genotype_C1": pd.Series(dtype=object),
                "genotype_M1": pd.Series(dtype=object),
            },
            index=pd.Index([], name="rsid", dtype=str),
        )
        pd.testing.assert_frame_equal(
            self.l.find_discordant_snps(child, mother), expected
        )

    def test_find_shared_dna_one_ind(self):
        self.run_find_shared_dna_test(self._test_find_shared_dna_one_ind)

    def _test_find_shared_dna_one_ind(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))

            d = ln.find_shared_dna([ind1], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 0
            assert len(d["two_chrom_shared_dna"]) == 0
            assert len(d["one_chrom_shared_genes"]) == 0
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._make_file_exist_assertions("ind1", exist="none", output_dir=tmpdir)

    def test_find_shared_dna_invalid_genetic_map(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))

            with self.assertLogs("lineage", level="WARNING") as logs:
                d = ln.find_shared_dna([ind1, ind2], genetic_map="test")
            assert logs.output == ["WARNING:lineage:Invalid genetic map"]

            assert len(d["one_chrom_shared_dna"]) == 0
            assert len(d["two_chrom_shared_dna"]) == 0
            assert len(d["one_chrom_shared_genes"]) == 0
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._make_file_exist_assertions(
                "ind1_ind2", exist="none", genetic_map="test", output_dir=tmpdir
            )
            assert list(Path(tmpdir).iterdir()) == []

    def test_find_shared_dna_rejects_duplicate_names(self):
        ln = Lineage()
        ln._resources = FakeResources(
            {"HapMap2": GeneticMap.uniform(chromosomes=["1"])}
        )
        first = self.simulate_snps(ln.create_individual("C1"), pos_max=30_000)
        second = self.simulate_snps(ln.create_individual("C1"), pos_max=30_000)
        with (
            patch.object(ln, "_resolve_regions") as resolve,
            patch.object(ln._resources, "get_genetic_map") as get_map,
            self.assertRaisesRegex(ValueError, "Duplicate participant name 'C1'"),
        ):
            ln.find_shared_dna(
                [first, second], genetic_map="invalid", save_output=False
            )
        resolve.assert_not_called()
        get_map.assert_not_called()

    def test_find_shared_dna_validates_build_without_remapping(self):
        ln = Lineage()
        genetic_map = GeneticMap.uniform(chromosomes=["1"])
        ln._resources = FakeResources({"HapMap2": genetic_map})
        first, second = [
            self.simulate_snps(
                ln.create_individual(name),
                pos_max=990_000,
                pos_step=900,
                insert_nulls=False,
            )
            for name in ("C1", "C2")
        ]
        second._snps = second.snps.rename(index=lambda rsid: f"{rsid}-alias")
        originals = [ind.snps.copy(deep=True) for ind in (first, second)]

        with (
            patch.object(first, "remap") as first_remap,
            patch.object(second, "remap") as second_remap,
            patch.object(
                ln._resources, "get_genetic_map", wraps=ln._resources.get_genetic_map
            ) as get_map,
            patch.object(ln._resources, "get_cytobands") as get_cytobands,
            patch("lineage._encode", wraps=_encode) as encode,
        ):
            for build in (36, 38, 0, None):
                second._build = build
                for individuals in ([first, second], [second, first]):
                    with self.subTest(build=build, first=individuals[0].name):
                        with self.assertRaisesRegex(ValueError, "C2.*GRCh37"):
                            ln.find_shared_dna(
                                individuals,
                                save_output=False,
                                exclude_regions=["1p36"],
                            )
                        self.assertEqual(first.build, 37)
                        self.assertEqual(second.build, build)
                        for ind, original in zip(
                            (first, second), originals, strict=True
                        ):
                            pd.testing.assert_frame_equal(ind.snps, original)
            get_map.assert_not_called()
            get_cytobands.assert_not_called()
            encode.assert_not_called()

            second._build = 37
            result = ln.find_shared_dna([first, second], save_output=False)
            for key in ("one_chrom_shared_dna", "two_chrom_shared_dna"):
                (segment,) = result[key].itertuples()
                assert (segment.start, segment.end, segment.snps) == (1, 989_101, 1100)
                self.assertAlmostEqual(segment.cMs, 0.9891)
            first_remap.assert_not_called()
            second_remap.assert_not_called()
            for ind, original in zip((first, second), originals, strict=True):
                self.assertEqual(ind.build, 37)
                pd.testing.assert_frame_equal(ind.snps, original)

    def test_find_shared_dna_uses_only_the_non_par_x_map(self):
        genetic_map = GeneticMap.from_frames(
            "HapMap2",
            {
                "X_par1": pd.DataFrame(
                    {"pos": [2_000_000], "rate": [2.0], "map": [0.0]}
                ),
                "X": pd.DataFrame(
                    {
                        "pos": [4_000_000, 5_000_000],
                        "rate": [4.0, 4.0],
                        "map": [0.0, 1.0],
                    }
                ),
                "X_par2": pd.DataFrame(
                    {"pos": [155_000_000], "rate": [8.0], "map": [0.0]}
                ),
            },
        )
        bands = pd.DataFrame(
            {
                "chrom": ["X"],
                "start": [0],
                "end": [155_270_560],
                "name": ["p11"],
                "gie_stain": ["gneg"],
            }
        )
        provider = FakeResources({"HapMap2": genetic_map}, cytobands=bands)
        x_positions = {"X": [2_500_000, 4_000_000, 5_000_000, 155_200_000]}
        mixed_positions = {
            **x_positions,
            "X_par1": [2_100_000, 2_200_000, 2_300_000, 2_400_000],
            "X_par2": [155_010_000, 155_040_000, 155_070_000, 155_100_000],
        }
        # Only the two non-PAR calls contribute to the 1 cM span.
        expected = pd.DataFrame(
            {
                "chrom": ["X"],
                "start": [4_000_000],
                "end": [5_000_000],
                "cMs": [1.0],
                "snps": [2],
            },
            index=pd.Index([1], name="segment"),
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            for case, positions in (("x", x_positions), ("mixed", mixed_positions)):
                output_dir = Path(tmpdir) / case
                ln = Lineage(output_dir=output_dir)
                ln._resources = provider
                markers = [
                    (chrom, pos)
                    for chrom, values in positions.items()
                    for pos in values
                ]
                raw = (
                    pd.DataFrame(
                        [
                            (f"rs{i}", chrom, pos, "AG")
                            for i, (chrom, pos) in enumerate(markers, 1)
                        ],
                        columns=["rsid", "chrom", "pos", "genotype"],
                    )
                    .to_csv(index=False)
                    .encode()
                )
                first = ln.create_individual("C1", raw)
                second = ln.create_individual("C2", raw)
                assert set(first.snps["chrom"]) == set(positions)
                result = ln.find_shared_dna(
                    [first, second], min_subsegment_cm=0.01, min_segment_snps=2
                )
                for key in ("one_chrom_shared_dna", "two_chrom_shared_dna"):
                    pd.testing.assert_frame_equal(
                        result[key], expected, check_dtype=False
                    )
                for kind in ("one_chrom", "two_chroms"):
                    (path,) = output_dir.glob(f"shared_dna_{kind}_*.csv")
                    saved = pd.read_csv(path, comment="#", index_col="segment")
                    pd.testing.assert_frame_equal(saved, expected, check_dtype=False)

    def test_find_shared_dna_two_chrom_shared(self):
        self.run_find_shared_dna_test(self._test_find_shared_dna_two_chrom_shared)

    def _test_find_shared_dna_two_chrom_shared(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))

            d = ln.find_shared_dna(
                [ind1, ind2], shared_genes=True, genetic_map="HapMap2"
            )

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            self._assert_shared_genes(d["two_chrom_shared_genes"], "default")
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._assert_autosomal_segment(d["two_chrom_shared_dna"])
            self._make_file_exist_assertions("ind1_ind2", output_dir=tmpdir)

    def test_find_shared_dna_two_chrom_shared_1000G(self):
        self.run_find_shared_dna_test_1000G(
            self._test_find_shared_dna_two_chrom_shared_1000G
        )

    def _test_find_shared_dna_two_chrom_shared_1000G(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"), pos_max=43800002)
            ind2 = self.simulate_snps(ln.create_individual("ind2"), pos_max=43800002)

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True, genetic_map="CEU")

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(d["one_chrom_shared_genes"], "1000G")
            self._assert_shared_genes(d["two_chrom_shared_genes"], "1000G")
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(
                d["one_chrom_shared_dna"],
                end=43_800_001,
                snps=4_337,
                full_cm=63.0402663602,
            )
            self._assert_autosomal_segment(
                d["two_chrom_shared_dna"],
                end=43_800_001,
                snps=4_337,
                full_cm=63.0402663602,
            )
            self._make_file_exist_assertions(
                "ind1_ind2", genetic_map="CEU", output_dir=tmpdir
            )

    def test_find_shared_dna_two_chrom_shared_three_ind(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_two_chrom_shared_three_ind
        )

    def _test_find_shared_dna_two_chrom_shared_three_ind(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))
            ind3 = self.simulate_snps(ln.create_individual("ind3"))

            d = ln.find_shared_dna([ind1, ind2, ind3], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            self._assert_shared_genes(d["two_chrom_shared_genes"], "default")
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._assert_autosomal_segment(d["two_chrom_shared_dna"])
            self._make_file_exist_assertions("ind1_ind2_ind3", output_dir=tmpdir)

    def test_find_shared_dna_two_chrom_shared_no_output(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_two_chrom_shared_no_output
        )

    def _test_find_shared_dna_two_chrom_shared_no_output(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True, save_output=False)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            self._assert_shared_genes(d["two_chrom_shared_genes"], "default")
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._assert_autosomal_segment(d["two_chrom_shared_dna"])
            self._make_file_exist_assertions(
                "ind1_ind2", exist="none", output_dir=tmpdir
            )

    def test_find_shared_dna_one_chrom_shared(self):
        self.run_find_shared_dna_test(self._test_find_shared_dna_one_chrom_shared)

    def _test_find_shared_dna_one_chrom_shared(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"), complement_genotype_one_chrom=True
            )

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 0
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._make_file_exist_assertions(
                "ind1_ind2", exist="one_chrom", output_dir=tmpdir
            )

    def test_find_shared_dna_one_chrom_shared_three_ind(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_one_chrom_shared_three_ind
        )

    def _test_find_shared_dna_one_chrom_shared_three_ind(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"), complement_genotype_one_chrom=True
            )
            ind3 = self.simulate_snps(ln.create_individual("ind3"))

            d = ln.find_shared_dna([ind1, ind2, ind3], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 0
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._make_file_exist_assertions(
                "ind1_ind2_ind3", exist="one_chrom", output_dir=tmpdir
            )

    def test_find_shared_dna_X_chrom_two_individuals_male(self):
        self.run_find_shared_dna_test_X(
            self._test_find_shared_dna_X_chrom_two_individuals_male
        )

    def _test_find_shared_dna_X_chrom_two_individuals_male(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(
                ln.create_individual("ind1"),
                chrom="X",
                pos_max=155270560,
                pos_step=1000,
                genotype="AA",
            )
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"),
                chrom="X",
                pos_max=155270560,
                pos_step=1000,
                genotype="AA",
            )

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 0
            self._assert_shared_genes(
                d["one_chrom_shared_genes"], "X_chrom", key="len2"
            )
            assert d["two_chrom_shared_genes"].empty
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_x_segment(
                d["one_chrom_shared_dna"], end=154_931_001, snps=150_725
            )
            self._make_file_exist_assertions(
                "ind1_ind2", exist="one_chrom", output_dir=tmpdir
            )

    def test_find_shared_dna_X_chrom_two_individuals_female(self):
        self.run_find_shared_dna_test_X(
            self._test_find_shared_dna_X_chrom_two_individuals_female
        )

    def _test_find_shared_dna_X_chrom_two_individuals_female(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(
                ln.create_individual("ind1"),
                chrom="X",
                pos_max=155270560,
                genotype="AC",
            )
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"),
                chrom="X",
                pos_max=155270560,
                genotype="AC",
            )

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(
                d["one_chrom_shared_genes"], "X_chrom", key="len2"
            )
            self._assert_shared_genes(
                d["two_chrom_shared_genes"], "X_chrom", key="len2"
            )
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._assert_x_segment(
                d["one_chrom_shared_dna"], end=154_930_001, snps=15_073
            )
            self._assert_x_segment(
                d["two_chrom_shared_dna"], end=154_930_001, snps=15_073
            )
            self._make_file_exist_assertions("ind1_ind2", output_dir=tmpdir)

    def test_find_shared_dna_stitches_isolated_two_copy_errors(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_stitches_isolated_two_copy_errors
        )

    def _test_find_shared_dna_stitches_isolated_two_copy_errors(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            # Each altered call keeps one allele in common.
            first = self.simulate_snps(ln.create_individual("C1"))
            second = self.simulate_snps(
                ln.create_individual("C2"),
                complement_genotype_one_chrom=True,
                complement_snp_step=5000,
            )

            d = ln.find_shared_dna([first, second], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            self._assert_shared_genes(d["one_chrom_shared_genes"], "default")
            self._assert_shared_genes(d["two_chrom_shared_genes"], "default")
            assert d["one_chrom_discrepant_snps"].empty
            assert d["two_chrom_discrepant_snps"].tolist() == ["rs5001", "rs10001"]
            self._assert_autosomal_segment(d["one_chrom_shared_dna"])
            self._assert_autosomal_segment(d["two_chrom_shared_dna"], snps=11_058)
            self._make_file_exist_assertions("C1_C2", output_dir=tmpdir)

    def test_find_shared_dna_gap_limits_and_final_length(self) -> None:
        # Each flank spans 2 cM. Only the physical gap changes between examples.
        for gap_bp in (1_200_000, 800_000):
            with self.subTest(gap_bp=gap_bp):
                self._check_shared_dna_gap(gap_bp)

    def _check_shared_dna_gap(self, gap_bp: int) -> None:
        right_start = 2_000_001 + gap_bp
        genetic_map = self._generate_test_genetic_map(
            pos=(1, 2_000_001, right_start, right_start + 2_000_000),
            rate=0,
            map_cMs=(0.0, 2.0, 2.8, 4.8),
        )
        self.l._resources = FakeResources(
            {"HapMap2": map_from_frames("HapMap2", genetic_map)}
        )
        left = np.linspace(1, 2_000_001, 1100, dtype=int)
        pos = np.r_[left, 2_000_001 + gap_bp // 2, left + right_start - 1]
        df = pd.DataFrame(
            {"chrom": "1", "pos": pos, "C1": "AA", "C2": "AA"},
            index=pd.Index([f"rs{i}" for i in range(len(pos))], name="rsid"),
        )
        df.loc["rs1100", "C2"] = "CC"
        people = [
            self.get_discordant_snps(self.l.create_individual(name), df)
            for name in ("C1", "C2")
        ]

        default = self.l.find_shared_dna(people, save_output=False)
        if gap_bp == 1_200_000:
            split = default
            joined = self.l.find_shared_dna(
                people, max_gap_bp=1_200_000, save_output=False
            )
        else:
            joined = default
            split = self.l.find_shared_dna(people, max_gap_cm=0.7, save_output=False)
        filtered = self.l.find_shared_dna(
            people, max_gap_bp=gap_bp, min_segment_cm=5, save_output=False
        )
        for key in ("one_chrom", "two_chrom"):
            segments = f"{key}_shared_dna"
            errors = f"{key}_discrepant_snps"
            assert list(split[segments].itertuples(index=False, name=None)) == [
                ("1", 1, 2_000_001, 2.0, 1100),
                ("1", right_start, right_start + 2_000_000, 2.0, 1100),
            ]
            assert split[errors].empty
            assert list(joined[segments].itertuples(index=False, name=None)) == [
                ("1", 1, right_start + 2_000_000, 4.8, 2200)
            ]
            assert joined[errors].tolist() == ["rs1100"]
            assert filtered[segments].empty
            assert filtered[errors].empty

    def test_find_shared_dna_no_shared_dna(self):
        self.run_find_shared_dna_test(self._test_find_shared_dna_no_shared_dna)

    def _test_find_shared_dna_no_shared_dna(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"), complement_genotype_two_chroms=True
            )

            d = ln.find_shared_dna([ind1, ind2], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 0
            assert len(d["two_chrom_shared_dna"]) == 0
            assert len(d["one_chrom_shared_genes"]) == 0
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._make_file_exist_assertions(
                "ind1_ind2", exist="plots", output_dir=tmpdir
            )

    def test_find_shared_dna_no_shared_dna_three_ind(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_no_shared_dna_three_ind
        )

    def _test_find_shared_dna_no_shared_dna_three_ind(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"), complement_genotype_two_chroms=True
            )
            ind3 = self.simulate_snps(ln.create_individual("ind3"))

            d = ln.find_shared_dna([ind1, ind2, ind3], shared_genes=True)

            assert len(d["one_chrom_shared_dna"]) == 0
            assert len(d["two_chrom_shared_dna"]) == 0
            assert len(d["one_chrom_shared_genes"]) == 0
            assert len(d["two_chrom_shared_genes"]) == 0
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0
            self._make_file_exist_assertions(
                "ind1_ind2_ind3", exist="plots", output_dir=tmpdir
            )

    def _generate_test_cytoBand_hg19_bands(self):
        return pd.DataFrame(
            {
                "chrom": ["1", "1", "1"],
                "start": [0, 50000000, 52000000],
                "end": [50000000, 52000000, 111800001],
                "name": ["p36.33", "p36.32", "q11"],
                "gie_stain": ["gneg", "gpos25", "gneg"],
            }
        )

    def _find_shared_dna_exclude_regions(self, exclude_regions, cytobands=None):
        if cytobands is None:
            cytobands = self._generate_test_cytoBand_hg19_bands()

        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))

            ln._resources = FakeResources(
                cytobands=cytobands, map_provider=ln._resources
            )
            return ln.find_shared_dna(
                [ind1, ind2], save_output=False, exclude_regions=exclude_regions
            )

    def test_find_shared_dna_exclude_regions(self):
        self.run_find_shared_dna_test(self._test_find_shared_dna_exclude_regions)

    def _test_find_shared_dna_exclude_regions(self):
        for exclude_regions in [
            [("1", 50000000, 52000000)],
            [("chr1", 50000000, 52000000)],
            (region for region in [("1", 50000000, 52000000)]),
            ["1p36.32"],
        ]:
            d = self._find_shared_dna_exclude_regions(exclude_regions)

            # the shared DNA segment is split at the excluded region
            for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
                assert len(d[key]) == 2
                assert (d[key]["end"] < 50000000).sum() == 1
                assert (d[key]["start"] > 52000000).sum() == 1
                assert d[key]["cMs"].sum() < 140.443968
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0

    def test_find_shared_dna_exclude_regions_sub_bands(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_regions_sub_bands
        )

    def _test_find_shared_dna_exclude_regions_sub_bands(self):
        # "1p36.3" includes sub-bands 1p36.33 and 1p36.32
        d = self._find_shared_dna_exclude_regions(["1p36.3"])

        for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
            assert len(d[key]) == 1
            assert d[key].loc[1]["start"] > 52000000

    def test_find_shared_dna_exclude_regions_invalid(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_regions_invalid
        )

    def _test_find_shared_dna_exclude_regions_invalid(self):
        for region in [
            "chr1p36",
            "1p12",
            ("1", 50000000),
            ("Z", 50000000, 52000000),
            ("1", "50000000", "52000000"),
            ("1", 50000000.0, 52000000.0),
            ("1", 0, 52000000),
            ("1", 52000000, 50000000),
            ("1", True, 52000000),
            ("1", np.timedelta64(500_001, "ns"), np.timedelta64(500_001, "ns")),
        ]:
            with self.assertRaises(ValueError) as cm:
                self._find_shared_dna_exclude_regions([region])
            assert str(region) in str(cm.exception)

        # a single region instead of an iterable of regions
        for exclude_regions in [
            "1p36.32",
            ("1", 50000000, 52000000),
            ["1", 50000000, 52000000],
            ("1", "50000000", "52000000"),
            ("1", 50000000.0, 52000000.0),
            {"chrom": "1", "start": 50000000, "end": 52000000},
        ]:
            with self.assertRaises(ValueError) as cm:
                self._find_shared_dna_exclude_regions(exclude_regions)
            assert "single region" in str(cm.exception)
            assert str(exclude_regions) in str(cm.exception)

        with self.assertRaises(TypeError) as cm:
            self._find_shared_dna_exclude_regions(None)
        assert "None" in str(cm.exception)

    def test_find_shared_dna_rejects_fractional_cytoband(self):
        bands = pd.DataFrame(
            {"chrom": ["1"], "name": ["p36"], "start": [9.5], "end": [10.5]}
        )
        with self.assertRaisesRegex(ValueError, "Invalid region: '1p36'"):
            self._find_shared_dna_exclude_regions(["1p36"], bands)

    def test_find_shared_dna_exclude_regions_no_cytobands(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(ln.create_individual("ind2"))

            def assert_cytobands_not_available():
                with self.assertRaises(ValueError) as cm:
                    ln.find_shared_dna(
                        [ind1, ind2], save_output=False, exclude_regions=["8p23.1"]
                    )
                assert "8p23.1" in str(cm.exception)
                assert "(chrom, start, end)" in str(cm.exception)

            for provider in (FakeResources(), FakeResources(fail_cytobands=True)):
                ln._resources = provider
                assert_cytobands_not_available()

    def test_find_shared_dna_exclude_regions_one_snp(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_regions_one_snp
        )

    def _test_find_shared_dna_exclude_regions_one_snp(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(ln.create_individual("C1"))
            ind2 = self.simulate_snps(ln.create_individual("C2"))

            # An isolated contradiction can stitch. The excluded SNP remains a break.
            ind2._snps.loc["rs2001", "genotype"] = "CC"

            # the region contains only the SNP at position 50000001
            d = ln.find_shared_dna(
                [ind1, ind2],
                save_output=False,
                exclude_regions=[("1", 50000001, 50000001)],
            )

            for key in ["one_chrom", "two_chrom"]:
                shared_dna = d[f"{key}_shared_dna"]
                assert list(
                    shared_dna[["start", "end"]].itertuples(index=False, name=None)
                ) == [
                    (10_001, 49_990_001),
                    (50_010_001, 111_700_001),
                ]
                assert d[f"{key}_discrepant_snps"].tolist() == ["rs2001"]

    def test_find_shared_dna_exclude_regions_band_start(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_regions_band_start
        )

    def _test_find_shared_dna_exclude_regions_band_start(self):
        # cytoBand starts are 0-based, so a band with start 50000001 begins after the SNP at
        # position 50000001, and a band with start 50000000 begins at that SNP
        for band_start, segment_end in [(50000001, 50000001), (50000000, 49990001)]:
            cytobands = self._generate_test_cytoBand_hg19_bands()
            cytobands.loc[1, "start"] = band_start

            d = self._find_shared_dna_exclude_regions(["1p36.32"], cytobands)

            for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
                assert len(d[key]) == 2
                assert d[key].loc[1]["end"] == segment_end
                assert d[key].loc[2]["start"] == 52000001

    def test_find_shared_dna_exclude_regions_X_chrom(self):
        self.run_find_shared_dna_test_X(
            self._test_find_shared_dna_exclude_regions_X_chrom
        )

    def _test_find_shared_dna_exclude_regions_X_chrom(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            ind1 = self.simulate_snps(
                ln.create_individual("ind1"),
                chrom="X",
                pos_max=155270560,
                genotype="AC",
            )
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"),
                chrom="X",
                pos_max=155270560,
                genotype="AC",
            )

            d = ln.find_shared_dna(
                [ind1, ind2],
                save_output=False,
                exclude_regions=[("chrX", 50000000, 52000000)],
            )

            for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
                assert len(d[key]) == 2
                assert d[key].loc[1]["end"] == 49990001
                assert d[key].loc[2]["start"] == 52000001
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0

    def test_find_shared_dna_exclude_regions_pileup_regions(self):
        chroms = ["6", "8", "17"]
        pos = np.arange(1, 60000001, 2000, dtype=np.int64)
        df = pd.DataFrame(
            {
                "chrom": np.repeat(chroms, len(pos)),
                "pos": np.tile(pos, len(chroms)),
                "ind1": "AA",
                "ind2": "AA",
            },
            index=pd.Index(
                [f"rs{i + 1}" for i in range(len(chroms) * len(pos))], name="rsid"
            ),
        )

        genetic_map = {}
        for chrom in chroms:
            genetic_map.update(
                self._generate_test_genetic_map(
                    chrom=chrom, pos=(1, 60000001), rate=(1, 0), map_cMs=(0, 60)
                )
            )

        # synthetic cytobands (not the UCSC coordinates of these bands)
        cytobands = pd.DataFrame(
            {
                "chrom": ["8", "8", "8", "17", "17", "17"],
                "start": [2000000, 6000000, 12000000, 38000000, 40000000, 45000000],
                "end": [6000000, 12000000, 16000000, 40000000, 45000000, 46000000],
                "name": ["p23.2", "p23.1", "p22", "q21.2", "q21.31", "q21.32"],
                "gie_stain": ["gpos75", "gneg", "gpos100", "gneg", "gpos25", "gneg"],
            }
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)
            ln._resources = FakeResources(
                {"HapMap2": map_from_frames("HapMap2", genetic_map)}, cytobands
            )

            ind1 = self.get_discordant_snps(ln.create_individual("ind1"), df)
            ind2 = self.get_discordant_snps(ln.create_individual("ind2"), df)

            # by default, shared DNA spans each chromosome
            d = ln.find_shared_dna([ind1, ind2], save_output=False)

            for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
                assert d[key]["chrom"].tolist() == chroms
                assert d[key]["start"].tolist() == [1, 1, 1]
                assert d[key]["end"].tolist() == [59998001, 59998001, 59998001]

            # shared DNA is split at the MHC region (chr6:28477797-33448354) and at the
            # synthetic bands 8p23.1 (chr8:6000001-12000000) and 17q21.31
            # (chr17:40000001-45000000)
            d = ln.find_shared_dna(
                [ind1, ind2], save_output=False, exclude_regions=PILEUP_REGIONS
            )

            for key in ["one_chrom_shared_dna", "two_chrom_shared_dna"]:
                assert d[key]["chrom"].tolist() == ["6", "6", "8", "8", "17", "17"]
                assert d[key]["start"].tolist() == [
                    1,
                    33450001,
                    1,
                    12000001,
                    1,
                    45000001,
                ]
                assert d[key]["end"].tolist() == [
                    28476001,
                    59998001,
                    5998001,
                    59998001,
                    39998001,
                    59998001,
                ]
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0

    def test_find_shared_dna_exclude_strand_ambiguous(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_strand_ambiguous
        )

    def _test_find_shared_dna_exclude_strand_ambiguous(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            # Strand filtering removes the altered A/T calls before compatibility is tested.
            ind1 = self.simulate_snps(ln.create_individual("ind1"))
            ind2 = self.simulate_snps(
                ln.create_individual("ind2"),
                complement_genotype_one_chrom=True,
                complement_snp_step=5000,
            )

            d = ln.find_shared_dna(
                [ind1, ind2], save_output=False, exclude_strand_ambiguous=True
            )

            assert len(d["one_chrom_shared_dna"]) == 1
            assert len(d["two_chrom_shared_dna"]) == 1
            assert len(d["one_chrom_discrepant_snps"]) == 0
            assert len(d["two_chrom_discrepant_snps"]) == 0

    def test_find_shared_dna_exclude_strand_ambiguous_homozygous(self):
        self.run_find_shared_dna_test(
            self._test_find_shared_dna_exclude_strand_ambiguous_homozygous
        )

    def _test_find_shared_dna_exclude_strand_ambiguous_homozygous(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ln = Lineage(output_dir=tmpdir)

            # AA and TT can't be distinguished from a strand flip, so the SNP is
            # strand-ambiguous even though the genotypes differ
            ind1 = self.simulate_snps(ln.create_individual("C1"))
            ind2 = self.simulate_snps(ln.create_individual("C2"))
            ind2._snps.loc["rs5001", "genotype"] = "TT"

            # The evaluated contradiction is stitched without adding support.
            d = ln.find_shared_dna([ind1, ind2], save_output=False)

            for key in ("one_chrom", "two_chrom"):
                assert len(d[f"{key}_shared_dna"]) == 1
                self._assert_autosomal_segment(d[f"{key}_shared_dna"], snps=11_059)
                assert d[f"{key}_discrepant_snps"].tolist() == ["rs5001"]

            d = ln.find_shared_dna(
                [ind1, ind2], save_output=False, exclude_strand_ambiguous=True
            )

            for key in ("one_chrom", "two_chrom"):
                assert len(d[f"{key}_shared_dna"]) == 1
                self._assert_autosomal_segment(d[f"{key}_shared_dna"], snps=11_059)
                assert d[f"{key}_discrepant_snps"].empty

    def test_find_discordant_snps_exclude_strand_ambiguous(self) -> None:
        df = pd.DataFrame(
            {
                "chrom": "1",
                "pos": [1, 2, 3, 4, 5],
                "C1": ["AA", "AA", "CC", "AG", "GA"],
                "M1": ["TT", "GG", "GG", "AG", "TC"],
                "F1": ["TT", "GG", "GG", "AG", None],
            },
            index=pd.Index(["rs1", "rs2", "rs3", "rs4", "rs5"], name="rsid"),
        )
        child, mother, father = self._discordance_people(df)
        find = self.l.find_discordant_snps
        assert find(child, mother).index.tolist() == ["rs1", "rs2", "rs3", "rs5"]
        for result in (
            find(child, mother, exclude_strand_ambiguous=True),
            find(child, mother, father, exclude_strand_ambiguous=True),
        ):
            assert result.index.tolist() == ["rs2", "rs5"]
            assert result.loc["rs5", ["genotype_C1", "genotype_M1"]].tolist() == [
                "AG",
                "CT",
            ]

    def test_discordance_filters_sons_x_using_only_child_and_mother(self) -> None:
        df = pd.DataFrame(
            {
                "chrom": "X",
                "pos": [1, 2, 3],
                "C2": ["AA", "CC", "G"],
                "M1": ["TT", "AA", "GA"],
                "F1": ["GG", "TT", "A"],
            },
            index=pd.Index(["rs1", "rs2", "rs3"], name="rsid"),
        )
        son, mother, father = self._discordance_people(df)
        result = self.l.find_discordant_snps(
            son, father, mother, exclude_strand_ambiguous=True
        )
        # The father's G cannot resolve the A/T ambiguity at rs1.
        assert result.index.tolist() == ["rs2"]
        assert result.loc["rs2"].tolist() == ["X", 2, "C", "T", "AA"]

        unknown = self.get_discordant_snps(self.l.create_individual("F1"), df.iloc[:0])
        result = self.l.find_discordant_snps(
            son, unknown, mother, exclude_strand_ambiguous=True
        )
        assert result.index.tolist() == ["rs2"]
        assert pd.isna(result.at["rs2", "genotype_F1"])

    def test_find_shared_dna_excludes_gap_before_segment_start(self):
        # 100 discordant SNPs at 1.0-1.1 Mb, a 20 cM gap, then 1250 matching SNPs
        # spanning 0.1 cM (21.1-21.2 Mb), below the default 0.75 cM threshold.
        pos1 = np.arange(1_000_000, 1_100_000, 1000, dtype=np.int64)
        pos2 = np.arange(21_100_000, 21_200_000, 80, dtype=np.int64)
        pos = np.concatenate([pos1, pos2])
        df = pd.DataFrame(
            {
                "chrom": "1",
                "pos": pos,
                "ind1": "AA",
                "ind2": ["CC"] * len(pos1) + ["AA"] * len(pos2),
            },
            index=pd.Index([f"rs{i + 1}" for i in range(len(pos))], name="rsid"),
        )
        genetic_map = self._generate_test_genetic_map(
            chrom="1", pos=(1, 30_000_000), rate=(1.0, 0.0), map_cMs=(0.0, 30.0)
        )

        ln = Lineage()
        ln._resources = FakeResources(
            {"HapMap2": map_from_frames("HapMap2", genetic_map)}
        )
        ind1 = self.get_discordant_snps(ln.create_individual("ind1"), df)
        ind2 = self.get_discordant_snps(ln.create_individual("ind2"), df)

        # Default 0.75 cM threshold should not emit the 0.1 cM matching run
        d = ln.find_shared_dna([ind1, ind2], save_output=False)
        assert len(d["one_chrom_shared_dna"]) == 0
        assert len(d["two_chrom_shared_dna"]) == 0

        # With a lower threshold, the reported cMs should match end - start (~0.1 cM)
        d_low = ln.find_shared_dna(
            [ind1, ind2], min_subsegment_cm=0.05, save_output=False
        )
        expected_cM = (pos2[-1] - pos2[0]) / 1e6
        for key in ("one_chrom_shared_dna", "two_chrom_shared_dna"):
            assert len(d_low[key]) == 1
            np.testing.assert_allclose(d_low[key].loc[1]["cMs"], expected_cM)


class TestCreateExampleDatasets(BaseLineageTestCase):
    """Tests for the create_example_datasets method."""

    def test_create_example_datasets(self):
        """Test that create_example_datasets generates valid files."""
        with tempfile.TemporaryDirectory() as tmpdir:
            prior_dir = Path(tmpdir) / "prior"
            prior_dir.mkdir()
            example_dir = Path(tmpdir) / "examples"
            with chdir(tmpdir):
                Lineage(resources_dir=prior_dir.name)
                ln = Lineage(output_dir=tmpdir, resources_dir=example_dir.name)
            paths = ln.create_example_datasets()

            # Verify all files created
            assert "parent" in paths
            assert "child" in paths
            assert "sibling1" in paths
            assert "sibling2" in paths

            for key, path in paths.items():
                assert Path(path).resolve().parent == example_dir.resolve()
                assert os.path.exists(path), f"File not created for {key}: {path}"
            assert list(prior_dir.iterdir()) == []
